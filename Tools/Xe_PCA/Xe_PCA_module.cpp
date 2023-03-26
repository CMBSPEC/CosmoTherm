//============================================================================//
// Author: Sandeep Acharya and JC (Jan 2023)
// Last modification: Jan 2023
// University of Manchester
// All rights reserved.
//============================================================================//
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

#include "routines.h"
#include "Integration_routines.h"
#include "Cosmos.h"

#include "Xe_PCA_module.hpp"
#include "ODE_solver_LA.h"

//============================================================================//
// select default configuration for PCA setup
//============================================================================//
string Xe_PCA_DIR="./Tools/Xe_PCA/Xe-PCA-database_Planck2018/";

using namespace std;
using namespace ODE_solver_LA;

//============================================================================//
//
// Functionality of Xe PCA projections [SA & JC, 29.01.2023]
//
//============================================================================//

//============================================================================//
// Class to read Xe PCA info
//============================================================================//
Xe_PCA_basis::Xe_PCA_basis()
{ init(Xe_PCA_DIR); }

Xe_PCA_basis::Xe_PCA_basis(string config_dir)
{ init(config_dir); }

Xe_PCA_basis::~Xe_PCA_basis()
{
    Normfac.clear();
    PCA_vectors.clear();
    zvals.clear();
    
    mui_means.clear();
    Covi.clear();
}

//============================================================================//
void Xe_PCA_basis::init(string config_dir)
{
    datadir=config_dir;

    //=========================================================================
    // read eigenmodes
    //=========================================================================
    ifstream ifile  ((config_dir+"./Xe_PCA_Info.dat").c_str());
    string line;

    getline(ifile, line); // header info
    zConf.resize(2);
    for(int k=0; k<2; k++) ifile >> zConf[k];
    ifile >> nz;
    getline(ifile, line); // to reach end of line [for whatever reason...]

    getline(ifile, line); // header info
    ifile >> mumax;
    getline(ifile, line); // to reach end of line [for whatever reason...]

    getline(ifile, line); // header info

    zvals.resize(nz, 0.0);
    PCA_vectors.resize(mumax+1, zvals);
    for(int iz=0; iz<nz; iz++)
    {
        ifile >> zvals[iz];

        for(int imu=1; imu<=mumax; imu++) // imu=0 is just null-vector
            ifile >> PCA_vectors[imu][iz];
    }
    
    //=========================================================================
    // compute simple norm
    //=========================================================================
    Normfac.resize(mumax+1);
    for(int imu=1; imu<=mumax; imu++)
    {
        Normfac[imu]=dot(Get_Ei(imu), Get_Ei(imu));
    }

    //output_Ei("./Xe_PCA_modes.dat");
    
    ifile.close();
    
    //=========================================================================
    // load covariance matrices
    //=========================================================================
    double dum;
    mui_means.resize(mumax);
    Covi.resize(mumax);
    
    ifstream ifileP ((config_dir+"./Planck_PCA_Info.dat").c_str());
    
    for(int mum=0; mum<mumax; mum++)
    {
        // mean values
        vector<double> dumv;
        getline(ifileP, line); // header info
        for(int l=0; l<=mum; l++)
        {
            ifileP >> dum;
            dumv.push_back(dum);
        }
        
        mui_means[mum]=dumv;
        getline(ifileP, line); //to reach end of line
        
        // covariances
        vector<vector<double>> dumM;
        getline(ifileP, line); //header info
        for(int r=0; r<=mum; r++)
        {
            dumv.clear();
            for(int c=0; c<=mum; c++)
            {
                ifileP >> dum;
                dumv.push_back(dum);
            }
            dumM.push_back(dumv);
            getline(ifileP, line); //to reach end of line
        }

        Covi[mum]=dumM;
    }

    ifileP.close();
}

//============================================================================//
// Class functions
//============================================================================//
vector<double> Xe_PCA_basis::Get_Ei(int imu)
{
    if(imu>mumax || imu<1) throw_error("Xe_PCA_basis::Get_Ei()", "mode not present", 1);

    return PCA_vectors[imu];
}

double Xe_PCA_basis::Get_Ei(int iz, int imu)
{
    if(iz>=nz || iz<0) throw_error("Xe_PCA_basis::Get_Ei()", "z out of range", 1);

    return Get_Ei(imu)[iz];
}

double Xe_PCA_basis::Get_Normfac(int imu)
{
    if(imu>mumax || imu<1) throw_error("Xe_PCA_basis::Get_Normfac()", "norm not present", 1);
    return Normfac[imu];
}

//============================================================================//
// to check all Ei as needed.
//============================================================================//
void Xe_PCA_basis::output_Ei(string fname)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    
    for(int iz=0; iz<nz; iz++)
    {
        ofile << zvals[iz] << " ";
        
        for(int imu=1; imu<=mumax; imu++)
            ofile << Get_Ei(iz, imu) << " ";
        
        ofile << endl;
    }
    
    ofile.close();
}

//============================================================================//
// convert Xe history to mui of Xe-PCAs [JC, 29.01.2023]
//============================================================================//
vector<double> Xe_PCA_basis::convert(const vector<double> &zain,
                                     const vector<double> &DXe_Xein)
{
    vector<double> za=zain, DXe_Xe=DXe_Xein;

    if(za[0]>za[1]){ za=reverse(za); DXe_Xe=reverse(DXe_Xe); }

    int nza=za.size();
    vector<double> mu_proj(mumax, 0.0);
    vector<double> Norm_proj(mumax, 0.0);
    vector<double> logz(nza);

    for(int iz=0; iz<nza; iz++) logz[iz]=log(za[iz]);
        
    int npol=4, istart=0;
    double y, dy;
    
    for(int iz=0; iz<Get_nz(); iz+=4) // skip points...
    {
        if(zvals[iz]>=za[0] && zvals[iz]<=za.back())
        {
            polint_JC(&logz[0], &DXe_Xe[0], nza, log(zvals[iz]), istart, npol, &y, &dy);
            
            for(int imu=0; imu<mumax; imu++)
            {
                mu_proj  [imu]+=Get_Ei(iz, imu+1)*y;
                Norm_proj[imu]+=Get_Ei(iz, imu+1)*Get_Ei(iz, imu+1);
            }
        }
    }

    for(int imu=0; imu<mumax; imu++) mu_proj[imu]/=Norm_proj[imu];

    if(verbosity>0)
    {
        cout << " Xe_PCA_basis :: mui = { ";
        for(int imu=0; imu<mumax; imu++) cout << mu_proj[imu] << " ";
        cout << "}" << endl;
    }
    
    return mu_proj;
}

vector<double> Xe_PCA_basis::convert(const vector<double> &zain,
                                     const vector<double> &Xein,
                                     const vector<double> &za_refin,
                                     const vector<double> &Xe_refin)
{
    vector<double> za=zain, Xe=Xein;
    vector<double> za_ref=za_refin, Xe_ref=Xe_refin;

    if(za[0]>za[1]){ za=reverse(za); Xe=reverse(Xe);}
    if(za_ref[0]>za_ref[1]){ za_ref=reverse(za_ref); Xe_ref=reverse(Xe_ref);}

    int nza=za.size();
    vector<double> logz(nza), logXe(nza);
    vector<double> z_int, DXe_Xe_int;

    for(int iz=0; iz<nza; iz++){ logz[iz]=log(za[iz]); logXe[iz]=log(Xe[iz]); }
        
    int npol=4, istart=0;
    double y, dy;
    
    // compute DXe/Xe after interpolating onto Xe_ref grid
    for(int iz=0; iz<(int)za_ref.size(); iz++)
    {
        if(za_ref[iz]>=za[0] && za_ref[iz]<=za.back())
        {
            polint_JC(&logz[0], &logXe[0], nza, log(za_ref[iz]), istart, npol, &y, &dy);
            z_int.push_back(za_ref[iz]);
            DXe_Xe_int.push_back(exp(y)/Xe_ref[iz]-1.0);
        }
    }
    
    return convert(z_int, DXe_Xe_int);
}

vector<double> Xe_PCA_basis::lnLike(const vector<double> &mui)
{
    double muLmax=min(mui.size(), mumax);
    vector<double> logLi(muLmax, 0.0);
    
    for(int mum=0; mum<muLmax; mum++)
    {
        for(int c=0; c<=mum; c++)
            for(int r=0; r<=mum; r++)
            {
                logLi[mum]+=(mui[c]-mui_means[mum][c])*Covi[mum][c][r]*(mui[r]-mui_means[mum][r])/2.0;
                // subtract values for mui=0
                logLi[mum]-= mui_means[mum][c]*Covi[mum][c][r]*mui_means[mum][r]/2.0;
            }
    }
    
    if(verbosity>0)
    {
        cout << " Xe_PCA_basis :: lnL = ";
        for(int mum=0; mum<muLmax; mum++) cout << logLi[mum] << " ";
        cout << endl;
    }

    return logLi;
}

//============================================================================
// tau integral
//============================================================================
struct dtau_dlnz_Info
{
    vector<double> lza, dtau_dlnz;
    int j, nz;
};

//============================================================================
double dtau_dlnz_eval(double lz1, void *p)
{
    dtau_dlnz_Info *D =(dtau_dlnz_Info *) p;
    double z1=exp(lz1), z=z1-1.0;
    
    int npol=4;
    double y, dy;
    polint_JC(&D->lza[0], &D->dtau_dlnz[0], D->nz, log(z), D->j, npol, &y, &dy);
    
    return y;
}

//============================================================================
double Xe_PCA_basis::tau_func(const vector<double> &zain,
                              const vector<double> &Xein,
                              Cosmos &cosm)
{
    vector<double> Xe=Xein;
    dtau_dlnz_Info D;
    D.lza=zain;
    D.dtau_dlnz=zain;
    D.j=0; D.nz=D.lza.size();
    
    if(D.lza[0]>D.lza[1]){ D.lza=reverse(D.lza); Xe=reverse(Xe);}
    
    if(D.lza[0]>0.01 || D.lza.back()<100.0)
        throw_error("Xe_PCA_basis::lnLike_tau", "Xe history not complete", 1);
    
    for(int iz=0; iz<D.nz; iz++)
    {
        double z=D.lza[iz];
        D.dtau_dlnz[iz]=-const_sigT*const_cl*cosm.NH(z)*Xe[iz]*cosm.dt_dz(z)*(1.0+z);
        D.lza[iz]=log(z);
    }
    
    double epsInt=1.0e-7, epsabs=1.0e-40, a=log(1.0+0.01), b=log(1.0+30.0);
    
    return Integrate_using_Patterson_adaptive(a, b, epsInt, epsabs, dtau_dlnz_eval, &D);
}

double Xe_PCA_basis::lnLike_tau(double tau, double tau_ref)
{
    return pow((tau-tau_ref)/0.007, 2)/2.0; // Planck 2018
}

//============================================================================
vector<double> Xe_PCA_basis::lnLike_tau(const vector<double> &zain,
                                        const vector<double> &Xein,
                                        Cosmos &cosm)
{
    double tau=tau_func(zain, Xein, cosm);
    double lnL=lnLike_tau(tau, 0.054);
    
    if(verbosity>0)
    {
        cout << " Xe_PCA_basis :: lnL_tau = " << lnL;
        cout << " tau = " << tau;
        cout << endl;
    }

    return {tau, 0.054, lnL};
}

vector<double> Xe_PCA_basis::lnLike_tau(const vector<double> &zain,
                                        const vector<double> &Xein,
                                        const vector<double> &zaref,
                                        const vector<double> &Xe_ref,
                                        Cosmos &cosm)
{
    double tau_ref=tau_func(zaref, Xe_ref, cosm);
    double tau    =tau_func(zain , Xein  , cosm);

    double lnL=lnLike_tau(tau, tau_ref);
    
    if(verbosity>0)
    {
        cout << " Xe_PCA_basis :: lnL_tau = " << lnL;
        cout << " tau = " << tau << " tau_ref " << tau_ref;
        cout << endl;
    }

    return {tau, tau_ref, lnL};
}

//============================================================================//
//============================================================================//
