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

#include "PS_models.hpp"
#include "Heater_mixing_terms.hpp"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

static string Heater_mixing_path=(string)THERMALIZEPATH+"./Transfer_Database/";

//==================================================================================================
// constructor and destructor
//==================================================================================================
Heater_mixing::Heater_mixing(Cosmos &cosm, int lmax)
{
    this->cosm=cosm;
    this->lmax=lmax;

    PSM=new LCDM_PS(0.002, 2.4e-9, 0.96, 0.0);

    init();
}

Heater_mixing::Heater_mixing(Cosmos &cosm, double k, int lmax)
{
    this->cosm=cosm;
    this->lmax=lmax;
    this->k=k;

    PSM=new LCDM_PS(0.002, 2.4e-9, 0.96, 0.0);

    init();
}

Heater_mixing::Heater_mixing(Cosmos &cosm, Gaussian_curvature_PS* PSM, int lmax)
{
    this->cosm=cosm;
    this->lmax=lmax;
    this->PSM=PSM;

    init();
}


Heater_mixing::Heater_mixing(Cosmos &cosm, Gaussian_curvature_PS* PSM, double k, int lmax)
{
    this->cosm=cosm;
    this->lmax=lmax;
    this->k=k;
    this->PSM=PSM;

    init();
}

Heater_mixing::~Heater_mixing()
{}

//==================================================================================================
// init function with real setup
//==================================================================================================
void Heater_mixing::init()
{
    Chebyshev_pmax=9;
    R_nu=cosm.R_Nu(1.0e+10);
    z_TC=1.0e+4;
    
    if(lmax<0)
    {
        use_TC_approx=1;
        lmax=-lmax;
        init_xarr(1.0e+2, 5.0e+6, z_arr, 800, 1, 0);
        return;
    }
    
    //----------------------------------------------------------------------------------------------
    // load database
    //----------------------------------------------------------------------------------------------
    string path=Heater_mixing_path, str;
    ifstream ifile;
    int numk, numz;
    
    cout << " Heater_mixing::init() : loading database from directory " << path << endl << endl;
    
    Theta_arr.resize(1+lmax);
    
    // ell=lmax+1 stands for the file with Theta^P_0 + Theta^P_2
    for(int ell=0; ell<=lmax+1; ell++)
    {
        const bool pol=(ell==lmax+1);
        ifile.open((path+"Theta_"+(pol ? "P0P2" : int_to_string(ell))+".dat").c_str(), ios::in | std::ios::binary);
        if(!ifile && pol) throw_error("Heater_mixing::init","Theta_P0P2.dat not found: create the database again", 5);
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
        vector<vector<double> > &data=(pol ? ThetaP_arr : Theta_arr[ell]);
        data.resize(numz, vector<double>(numk));
        
        for(int iz=0; iz<numz; iz++)
            for(int ik=0; ik<numk; ik++) ifile >> data[numz-1-iz][ik];
        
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
        kD_Mpc=kD*const_Mpc;  // convert to Mpc^-1
        klim_z=max(4.0, kD_Mpc*4.0);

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
        // BUG fixed 06/09/2026 [JC+Codex]
        //dPell[l]= l*Pell[l-1]+x*dPell[l-2];
        dPell[l]= l*Pell[l-1]+x*dPell[l-1];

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
    
    if(k>k_arr.back() || z_arr[iz]>z_TC) return Theta_tc(iz, k, ell);
    //if(k>k_arr.back() || (k<kD_Mpc/2.0 && z_arr[iz]>z_TC) ) return Theta_tc(iz, k, ell);
    //if(k>k_arr.back()) return Theta_tc(iz, k, ell);

    // get k-index
    if(!check_xrange(log(k), lk_arr, 0, "Heater_mixing::Theta")) return 0.0;

    // interpolate in logk
    double y, dy;
    int istart=0;
    polint_JC(&lk_arr[0], &Theta_arr[ell][iz][0], Get_nk(), log(k), istart, npol, &y, &dy);
    
    return y;
}

//==================================================================================================
// Theta^P_0 + Theta^P_2; in tight coupling Theta^P_0 = 5/4 Theta_2 and Theta^P_2 = 1/4 Theta_2
//==================================================================================================
double Heater_mixing::ThetaP(int iz, double k)
{
    if(!with_polarization) return 0.0;

    if(use_TC_approx || k>k_arr.back() || z_arr[iz]>z_TC) return 1.5*Theta(iz, k, 2);

    if(!check_xrange(log(k), lk_arr, 0, "Heater_mixing::ThetaP")) return 0.0;

    double y, dy;
    int istart=0;
    polint_JC(&lk_arr[0], &ThetaP_arr[iz][0], Get_nk(), log(k), istart, npol, &y, &dy);

    return y;
}

//==================================================================================================
// Heating by the quadrupole, 9/2 Theta_2^2 - 1/2 Theta_2 (Theta^P_0 + Theta^P_2) [arXiv:1202.0057],
// for two modes. In tight coupling this is 15/4 Theta_2^2, as needed for the damping scale with
// polarization: 15/4 (8/15)^2 = 16/15.
//==================================================================================================
double Heater_mixing::Quadrupole_heating(int iz, double k1, double k2)
{
    double T1=Theta(iz, k1, 2), T2=Theta(iz, k2, 2);

    return 9.0/2.0*T1*T2 - (T1*ThetaP(iz, k2) + T2*ThetaP(iz, k1))/4.0;
}

//==================================================================================================
// heating matrix elements
//==================================================================================================
double Heater_mixing::Mhat(int iz, double k1, double k2, int ell)
{
    update_redshift(z_arr[iz]);

    double Mell=0.0;

    if(ell==0) Mell=  Quadrupole_heating(iz, k1, k2)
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
        Mell = Quadrupole_heating(iz, k1, k2) * Pell[2]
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
        // BUG fixed 06/09/2026 [JC+Codex]
        //Mell+=-9.0/28.0* Theta(iz, k2, 1)*Theta(iz, k1, 2)*(5.0*mu2*mu1*mu1-2.0*mu1*mu12-mu2);
        Mell+=-9.0/28.0* Theta(iz, k2, 1)*Theta(iz, k1, 2)*(5.0*mu2*mu1*mu1-2.0*mu1*mu12-mu2);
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
        Mell = Quadrupole_heating(iz, k1, k1) + 3.0*pow(Theta(iz, k1, 1), 2);
        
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
double epsrel_g2=1.0e-5;
double epsrel_g1=1.0e-5;

double epsabs_k2(int ell)            // IMPORTANT: k2 integral is ~1! Only Delta(k) * I2 is small...
{
    return 1.0e-6;

    if(ell==0) return 1.0e-8;        // for > 1e-8 one see small noise at late times and small scales
    if(ell==1) return 1.0e-8;
    if(ell==2) return 1.0e-8;
    
    return 1.0e-4;
}

double epsabs_k1(int ell)
{
//    return 1.0e-15;

    if(ell==0) return 1.0e-16;       // average heating rate for LCDM model ~ 1e-11 at late times...
    if(ell==1) return 1.0e-18;
    if(ell==2) return 1.0e-18;
    if(ell==3) return 1.0e-20;

    return 1.0e-16;
}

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
    //double epsabs=epsabs_k2(ell)/(ku-kl), epsrel=epsrel_g2;
    double epsabs=epsabs_k2(ell), epsrel=epsrel_g2;

    k2_integral_info D={k1, ell, iz, this};

    return Integrate_using_Patterson_adaptive(kl, ku, epsrel, epsabs, dk2_integral, &D);
}

double Heater_mixing::k2_integral(int iz, double k1, int ell)
{
    double r=1.0e-300;

    //return Mhat_av(iz, k, k1, ell);
    
    // when the k-vector is a very small perturbation, integral analytic
    //if(k/k1<1.0e-3 && k1<=kD_Mpc/4.0) r=Mhat_av(iz, k, k1, ell);
    if(k/k1<1.0e-3) r=Mhat_av(iz, k, k1, ell);
    else r=k2_integral_full(iz, k1, ell);
        
    return r;
}

//==================================================================================================
void Heater_mixing::output_integrand_k1(double z, double k, string fname, bool use_approx)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    Set_k(k);
    int iz=Get_z_index(z);
    update_redshift(z_arr[iz]);

    int nk=3000;
    vector<double> ka;
    init_xarr(1.0e-4, klim_z, ka, nk, 1, 0);

    if(use_approx) Switch_to_using_approximation();
    
    for(int ik=0; ik<nk; ik++)
    {
        ofile << ka[ik] << " "
              << k2_integral(iz, ka[ik], 0) << " "
              << k2_integral(iz, ka[ik], 1) << " "
              << k2_integral(iz, ka[ik], 2) << endl;
    }

    Switch_to_using_Database();
    
    ofile.close();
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

double dk1_integral_1_k(double l_k1, void *p)
{
    double k1=1.0/l_k1;
    return k1*k1*dk1_integral(k1, p);
}

//==================================================================================================
double Heater_mixing::k1_integral_log(int iz, int ell)
{
    update_redshift(z_arr[iz]);
    
    double kmin=1.0e-4, kmax=min(klim_z, PSM->Get_kmax());
    double kl=log(kmin), ku=log(kmax);
    double r=0.0, epsabs=epsabs_k1(ell), epsrel=epsrel_g1;
    int neval=0;

    k1_integral_info D={ell, iz, this};

    double ka=kl, kb, r1;
    int nkint=4*log10(kmax/kmin);
    vector<double> kTint;
    init_xarr(kmin, kmax, kTint, nkint, 1, 0);
    
    for(int j=0; j<nkint; j++)
    {
        kb=min(ku, log(kTint[j])); r1=0.0;
        Integrate_using_Chebyshev(ka, kb, Chebyshev_pmax, -epsrel, epsabs, dk1_integral_log, &D, &neval, &r1);
        r+=r1; //epsabs=max(epsabs, abs(r)*epsrel);
        ka=kb;
    }
    
    return r;
}

//==================================================================================================
double Heater_mixing::k1_integral_lin(int iz, int ell)
{
    update_redshift(z_arr[iz]);
    
    double kmin=1.0e-4, kmax=min(klim_z, PSM->Get_kmax());
    double kl=kmin, ku=kmax;
    double r=0.0, epsabs=epsabs_k1(ell), epsrel=epsrel_g1;
    int neval=0;

    k1_integral_info D={ell, iz, this};

    double ka=kl, kb, r1;
    int nkint=10*log10(kmax/kmin);
    vector<double> kTint;
    init_xarr(kmin, kmax, kTint, nkint, 1, 0);
    
    for(int j=0; j<nkint; j++)
    {
        kb=min(ku, kTint[j]); r1=0.0;
        Integrate_using_Chebyshev(ka, kb, Chebyshev_pmax, -epsrel, epsabs, dk1_integral, &D, &neval, &r1);
        r+=r1; //epsabs=max(epsabs, abs(r)*epsrel);
        ka=kb;
    }
    
    return r;
}

//==================================================================================================
double Heater_mixing::k1_integral_1_k(int iz, int ell)
{
    update_redshift(z_arr[iz]);
    
    double kmin=1.0e-4, kmax=min(klim_z, PSM->Get_kmax());
    double kl=1.0/kmax, ku=1.0/kmin;
    double r=0.0, epsabs=epsabs_k1(ell), epsrel=epsrel_g1;
    int neval=0;

    k1_integral_info D={ell, iz, this};

    double ka=kl, kb, r1;
    int nkint=4*log10(kmax/kmin);
    vector<double> kTint;
    init_xarr(kmin, kmax, kTint, nkint, 1, 0);
    
    for(int j=0; j<nkint; j++)
    {
        kb=min(ku, kTint[j]); r1=0.0;
        Integrate_using_Chebyshev(ka, kb, Chebyshev_pmax, -epsrel, epsabs, dk1_integral_1_k, &D, &neval, &r1);
        r+=r1; //epsabs=max(epsabs, abs(r)*epsrel);
        ka=kb;
    }
    
    return r;
}

double Heater_mixing::k1_integral(int iz, int ell)
{ return k1_integral_lin(iz, ell); }
//{ return k1_integral_log(iz, ell); }
//{ return k1_integral_1_k(iz, ell); }

//==================================================================================================
void Heater_mixing::output_Theta_ell_k_examples(double z, string fname, bool use_approx)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    vector<double> kvals;
    int nk=3000, iz=Get_z_index(z);
    init_xarr(0.01, 99.0, kvals, nk, 1, 0);

    if(use_approx) Switch_to_using_approximation();
    
    for(int ik=0; ik<nk; ik++)
    {
        ofile << kvals[ik] << " "
              << Theta(iz, kvals[ik], 0) << " "
              << Theta(iz, kvals[ik], 1) << " "
              << Theta(iz, kvals[ik], 2) << endl;
    }

    Switch_to_using_Database();
    
    ofile.close();
}

//==================================================================================================
void Heater_mixing::output_Heating_rates_examples(double kv, string fname, bool use_approx)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    Set_k(kv);

    if(use_approx) Switch_to_using_approximation();

    cout << "\n Starting output" << flush << "\033[25G";

    for(int iz=Get_nz()-1; iz>=0; iz--)
    {
        double zv=z_arr[iz];
        cout << setw(14) << iz << "\t"
             << scientific << setprecision(6) << zv
             << flush << "\033[0E" << "\033[25G";
        
        ofile << 1.0/(1.0+zv) << " "
              << k1_integral(iz, 0) << " "
              << k1_integral(iz, 1) << " "
              << k1_integral(iz, 2) << " "
              << k1_integral(iz, 3) << " "
              << endl;
    }

    cout << "\033[0E" << " --> Done " << "\033[0K" << endl;

    Switch_to_using_Database();
    ofile.close();
}

//==================================================================================================
string Heater_mixing::generate_name(string tag, bool use_approx)
{
    if(tag.size() >= 4 && tag.substr(tag.size() - 4) == ".dat") tag.erase(tag.size() - 4);
    
    return tag+"_"+PSM->Get_model()+(use_approx ? "_TC.dat" : ".dat");
}

//==================================================================================================
void Heater_mixing::create_Heating_rate_Database(string tag, vector<double> kvals, int lmax, bool use_approx)
{
    if(use_approx) Switch_to_using_approximation();

    cout << " Computing heating rates up to lmax = " << lmax
         << " for " << kvals.size() << " k-values " << endl;
    cout << " The PS model is " << Get_model() << endl;
    if(use_approx) cout << " Using TC transfer function approximations " << endl;

    for(int ell=0; ell<=lmax; ell++)
    {
        string add=generate_name(tag, use_approx);
        ofstream ofile((Heater_mixing_path+"./Heating_rate_Database_ell_"+int_to_string(ell)+add).c_str());
        ofile.precision(16);

        // added header info for compatibility with reader [06/09/2026 JC+Codex]
        ofile << "# " << kvals.size() << " " << Get_nz() << endl << "# ";
        for(int ik=0; ik<(int)kvals.size(); ik++) ofile << kvals[ik] << " ";
        ofile << endl;

        cout << "\n Starting output for ell= " << ell << flush << "\033[40G";

        for(int iz=Get_nz()-1; iz>=0; iz--)
        {
            cout << setw(14) << iz << "\t"
                 << scientific << setprecision(6) << z_arr[iz]
                 << flush << "\033[0E" << "\033[40G";
            
            ofile << z_arr[iz] << " ";
            for(int ik=0; ik<(int)kvals.size(); ik++)
            {
                Set_k(kvals[ik]);
                ofile << k1_integral(iz, ell) << " ";
            }
            ofile << endl;
        }
        cout << "\033[0E" << " --> ell= " << ell << " Done " << "\033[0K";
        
        ofile.close();
    }

    cout << endl << endl;
    
    Switch_to_using_Database();
}

//==================================================================================================
void Heater_mixing::create_Heating_rate_Database(string tag, int nthreads, vector<double> kvals, int lmax, bool use_approx)
{
    if(use_approx) Switch_to_using_approximation();

    nthreads=min(kvals.size(), min(get_max_threads(), nthreads));
    string str_nthreads=int_to_string(nthreads);
    system(("export OMP_NUM_THREADS="+str_nthreads).c_str());
    setenv("OMP_NUM_THREADS", str_nthreads.c_str(), true);
    set_num_threads(nthreads);

    // create copies of the heater according to the number of threads that a being used
    vector<Heater_mixing> Hk(nthreads, *this);  // kvalues are the ones that are being split up across cores
    setup_nested_Chebyshev_table(Chebyshev_pmax, 0);

    cout << " Computing heating rates up to lmax = " << lmax
         << " for " << kvals.size() << " k-values and nthreads = " << nthreads << endl;
    cout << " The PS model is " << Get_model() << endl;
    if(use_approx) cout << " Using TC transfer function approximations " << endl;

    vector<vector<vector<double>>> data(lmax+1, vector<vector<double>>(Get_nz(), vector<double>(kvals.size(), 0)));
    
    for(int ell=0; ell<=lmax; ell++)
    {
        cout << "\n Starting output for ell= " << ell << flush << "\033[40G";
        
        for(int iz=Get_nz()-1; iz>=0; iz--)
        {
            cout << setw(14) << iz << "\t"
                 << scientific << setprecision(6) << z_arr[iz]
                 << flush << "\033[0E" << "\033[40G";
            
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1) shared(ell, Hk, iz, kvals, data)
#endif
            for(int ik=0; ik<(int)kvals.size(); ik++)
            {
                int tid = get_thread_num(); // use the copy of the database for each thread
                Hk[tid].Set_k(kvals[ik]);
                data[ell][iz][ik] = Hk[tid].k1_integral(iz, ell);
            }
        }

#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif
        cout << "\033[0E" << " --> ell= " << ell << " Done " << "\033[0K";
    }

    cout << " Writing output" << endl;

    for(int ell=0; ell<=lmax; ell++)
    {
        string add=generate_name(tag, use_approx);
        ofstream ofile((Heater_mixing_path+"./Heating_rate_Database_ell_"+int_to_string(ell)+add).c_str());
        ofile.precision(16);
        
        // nk and nz + kvalues
        ofile << "# " << kvals.size() << " " << Get_nz() << endl << "# ";
        for(int ik=0; ik<(int)kvals.size(); ik++)
            ofile << kvals[ik] << " ";
        ofile << endl;
        
        for(int iz=Get_nz()-1; iz>=0; iz--)
        {
            double zv=z_arr[iz];
            ofile << scientific << zv << " ";
            for(int ik=0; ik<(int)kvals.size(); ik++)
                ofile << data[ell][iz][ik] << " ";
            ofile << endl;
        }
        
        ofile.close();
    }

    cout << "\033[0E" << " --> Done " << endl << endl;
    
    Switch_to_using_Database();
}

//==================================================================================================
void Heater_mixing::load_Heating_rate_Database(string tag, int lmax, bool use_approx)
{
    //----------------------------------------------------------------------------------------------
    // load database
    //----------------------------------------------------------------------------------------------
    string str;
    ifstream ifile;
    int numk, numz;
    
    //cout << " Heater_mixing::load_Heating_rate_Database() : loading source function database from directory "
    //     << Heater_mixing_path << endl << endl;
    
    lza_S.clear();
    lka_S.clear();
    S_arr.clear();
    S_arr.resize(1+lmax);
    
    for(int ell=0; ell<=lmax; ell++)
    {
        string add=generate_name(tag, use_approx);
        ifile.open((Heater_mixing_path+"./Heating_rate_Database_ell_"+int_to_string(ell)+add).c_str());
        if(!ifile) throw_error("Heater_mixing::load_Heating_rate_Database","file not found", 5);
 
        // get kvalues
        ifile >> str; ifile >> numk; ifile >> numz;
        if(ell==0) { lka_S.resize(numk, 0.0); lza_S.resize(numz, 0.0); }
        ifile >> str;
        for(int ik=0; ik<numk; ik++){ ifile >> lka_S[ik]; lka_S[ik]=log(lka_S[ik]); }

        // read data block
        S_arr[ell].resize(numz, vector<double>(numk));

        for(int iz=0; iz<numz; iz++)
        {
            // reorder in redshift
            ifile >> lza_S[numz-1-iz]; lza_S[numz-1-iz]=log(lza_S[numz-1-iz]);
            for(int ik=0; ik<numk; ik++) ifile >> S_arr[ell][numz-1-iz][ik];
        }
        
        ifile.close();
    }
}

//==================================================================================================
void compute_coefficients_pol_Heater(double *a, double x, double *xv)
{
//    a[0]=a[3]=0.0; a[1]= (x - xv[2])/(xv[1] - xv[2]); a[2]= (x - xv[1])/(xv[2] - xv[1]); // linear interpolation

    a[0]= (x - xv[1])*(x - xv[2])*(x - xv[3])/((xv[0] - xv[1])*(xv[0] - xv[2])*(xv[0] - xv[3]));
    a[1]= (x - xv[0])*(x - xv[2])*(x - xv[3])/((xv[1] - xv[0])*(xv[1] - xv[2])*(xv[1] - xv[3]));
    a[2]= (x - xv[0])*(x - xv[1])*(x - xv[3])/((xv[2] - xv[0])*(xv[2] - xv[1])*(xv[2] - xv[3]));
    a[3]= (x - xv[0])*(x - xv[1])*(x - xv[2])/((xv[3] - xv[0])*(xv[3] - xv[1])*(xv[3] - xv[2]));

    return;
}

//==================================================================================================
// mixing source function
//==================================================================================================
double Heater_mixing::eval_Source_function(double z, double k, int ell)
{
    double lk=max(log(k+1.0e-300), lka_S[0]+log(1.05)), lz=log(z);
    // evaluate using kmax for k>kmax
    lk=min(lk, lka_S.back()-log(1.05));
    
    if(lk<lka_S[0] || lk>lka_S.back() || lz<lza_S[0] || lz>lza_S.back()) return 0.0;
    
    unsigned long lx=0, ly=0;
    locate_JC(&lza_S[0], lza_S.size(), lz, &lx);
    locate_JC(&lka_S[0], lka_S.size(), lk, &ly);
    
    lx=max(0, min(lx, lza_S.size()-4));
    ly=max(0, min(ly, lka_S.size()-4));

    //============================================================================================
    // center interpolation point
    //============================================================================================
    if(lx>=1) lx-=1;
    if(ly>=1) ly-=1;

    //============================================================================================
    // Coefficients for 1-D interpolations
    //============================================================================================
    double a[4], b[4];
    compute_coefficients_pol_Heater(a, lz, &lza_S[lx]);
    compute_coefficients_pol_Heater(b, lk, &lka_S[ly]);

    //============================================================================================
    // The 2-D interpolate value
    //============================================================================================
    double fxy=0.0, fx;
    for(int i=0; i<4; i++)
    {
        fx=0.0;
        for(int k=0; k<4; k++) fx+=a[k]*S_arr[ell][k+lx][i+ly]; // interpolation in x == z
        fxy+=b[i]*fx;                                           // interpolation in y == k
    }
    
    return fxy;
}

//==================================================================================================
//==================================================================================================
