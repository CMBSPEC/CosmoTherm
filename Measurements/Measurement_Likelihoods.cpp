//============================================================================//
// Author: JC (Feb 2023)
// Last modification: Feb 2023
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
#include <algorithm>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "ODE_solver_LA.h"
#include "Measurement_Likelihoods.hpp"

//============================================================================//
// select data directory
//============================================================================//
string Data_DIR="./Measurements/";

using namespace std;
using namespace ODE_solver_LA;

//============================================================================//
// Class for using distortion data
//============================================================================//
Distortion_Data::Distortion_Data()
{
    // nu in GHz
    fac_DT2DI=2.0*const_kB/const_cl/const_cl* 1.0e+18 * 1.0e+23;
    lnL0=0.0;
}

Distortion_Data::~Distortion_Data()
{
    nu.clear();
    DI.clear();
    DI_G.clear();
    DI_Y.clear();
    DI_gal.clear();
    iCov.clear();
}

//============================================================================//
// to check all Ei as needed.
//============================================================================//
void Distortion_Data::output_DI_and_error(string fname)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    
    for(int inu=0; inu<(int)nu.size(); inu++)
        ofile << nu[inu]*1.0e+9 * const_h_kb/2.7255 << " "
              //<< nu[inu] << " "
              << DI[inu] << " "
              << 1.0/sqrt(iCov[inu][inu]) << " "
              << DI_gal[inu] << endl;
    
    ofile.close();
}

double Distortion_Data::avec_Cinv_bvec(vector<double> &avec, vector<double> &bvec)
{
    double M=0.0;
    for(int c=0; c<(int)iCov.size(); c++)
        for(int r=0; r<(int)iCov.size(); r++)
            M+=avec[c] * iCov[c][r] * bvec[r];
    
    return M;
}

double Distortion_Data::eval_lnLike(const vector<double> &DI_m)
{
    double lnL=0.0;
    for(int c=0; c<(int)iCov.size(); c++)
        for(int r=0; r<(int)iCov.size(); r++)
            lnL+=(DI_m[c]-DI[c])*iCov[c][r]*(DI_m[r]-DI[r])/2.0;
    
    return lnL-lnL0;
}

double Distortion_Data::eval_lnLike_uplim(const vector<double> &DI_m)
{
    double lnL=0.0;
    for(int c=0; c<(int)iCov.size(); c++)
        for(int r=0; r<(int)iCov.size(); r++)
            if(DI_m[r]-DI[r]>0.0 && DI_m[c]-DI[c]>0.0)
                lnL+=(DI_m[c]-DI[c])*iCov[c][r]*(DI_m[r]-DI[r])/2.0;

    return lnL-lnL0;
}

vector<double> Distortion_Data::interpolate_on_data(const vector<double> &nu_m,
                                                    const vector<double> &DI_m)
{
    int npol=4, istart=0;
    double dy;
    vector<double> DI_int(nu.size(), 0.0);

    for(int inu=0; inu<(int)nu.size(); inu++)
    {
        if(nu[inu]==nu_m[0]) DI_int[inu]=DI_m[0];
        else if(nu[inu]==nu_m.back()) DI_int[inu]=DI_m.back();
        else if(nu[inu]>nu_m[0] && nu[inu]<nu_m.back())
            polint_JC(&nu_m[0], &DI_m[0], nu_m.size(), nu[inu],
                      istart, npol, &DI_int[inu], &dy);
    }
    
    return DI_int;
}

//============================================================================//
// deprojections of DT and y
//============================================================================//
void Distortion_Data::init_DI_G_Y(double T0)
{
    // temperature shift and y spectra
    DI_G=nu;
    DI_Y=nu;
    for(int inu=0; inu<(int)nu.size(); inu++)
    {
        double x=nu[inu]*1.0e+9*const_h_kb/T0;
        DI_G[inu]=2.0*const_h/const_cl/const_cl*pow(nu[inu]*1.0e+9, 3)
                     *x*exp(-x)/pow(one_minus_exp_mx(x), 2) * 1.0e+23;
        
        // y-distortion spectrum
        DI_Y[inu]=DI_G[inu]*(x*(1.0+exp(-x))/one_minus_exp_mx(x)-4.0);
    }
    
    return;
}

//============================================================================//
// deprojections of DT & y only
//============================================================================//
vector<double> Distortion_Data::deproject_DT(vector<double> &DI_m)
{
    // compute temperature projection
    double G2=0.0, D_T=0.0;
    for(int c=0; c<(int)nu.size(); c++)
        for(int r=0; r<(int)nu.size(); r++)
        {
            G2 +=DI_G[c]*iCov[c][r]*DI_G[r];
            D_T+=DI_m[c]*iCov[c][r]*DI_G[r];
        }
    D_T/=G2;
    
//    ofstream ofile("./temp_T.dat");
//    ofile.precision(10);
//
    for(int inu=0; inu<(int)nu.size(); inu++)
    {
//        ofile << nu[inu] << " " << DI_m[inu] << " ";
        DI_m[inu]-=D_T*DI_G[inu];
//        ofile << DI_m[inu] << endl;
    }
    
//    ofile.close();
    
    return {D_T, 0};
}

vector<double> Distortion_Data::deproject_DTy(vector<double> &DI_m)
{
    // compute temperature and y projections
    double G2=0.0, Y2=0.0, GY=0.0, IG=0.0, IY=0.0;
    for(int c=0; c<(int)nu.size(); c++)
        for(int r=0; r<(int)nu.size(); r++)
        {
            G2 +=DI_G[c]*iCov[c][r]*DI_G[r];
            Y2 +=DI_Y[c]*iCov[c][r]*DI_Y[r];
            GY +=DI_G[c]*iCov[c][r]*DI_Y[r];
            IG +=DI_m[c]*iCov[c][r]*DI_G[r];
            IY +=DI_m[c]*iCov[c][r]*DI_Y[r];
        }
    
    // solve mini-system
    vector<double> x(2, 0.0), b(2, 0.0);
    ODE_solver_matrix M;
    
    b[0]=IG; b[1]=IY;
    M.save_info(2, 0, 0, G2); M.save_info(2, 1, 0, GY);
    M.save_info(2, 0, 1, GY); M.save_info(2, 1, 1, Y2);

    ODE_Solver_Solve_LA_system_Gaussian(M, b, x);

    double D_T=x[0], y=x[1];

//    ofstream ofile("./temp_Ty.dat");
//    ofile.precision(10);
//
    for(int inu=0; inu<(int)nu.size(); inu++)
    {
//        ofile << nu[inu] << " " << DI_m[inu] << " ";
        DI_m[inu]-=D_T*DI_G[inu]+y*DI_Y[inu];
//        ofile << DI_m[inu] << endl;
    }
    
//    ofile.close();

    return {D_T, y};
}

//============================================================================//
// deprojections of DT & galaxy and y optionally
//============================================================================//
vector<double> Distortion_Data::deproject_DT_gal(vector<double> &DI_m)
{
    // compute temperature and gal projections
    vector<vector<double>> datavecs;
    datavecs.push_back(DI_G);
    datavecs.push_back(DI_gal);
    datavecs.push_back(DI_m);

    // solve mini-system
    vector<double> x(2, 0.0), b(2, 0.0);
    ODE_solver_matrix M;
    
    b[0]=avec_Cinv_bvec(datavecs[2], datavecs[0]);
    b[1]=avec_Cinv_bvec(datavecs[2], datavecs[1]);
    
    for(int c=0; c<2; c++)
        for(int r=0; r<2; r++)
            M.save_info(2, c, r, avec_Cinv_bvec(datavecs[c], datavecs[r]));
    
    ODE_Solver_Solve_LA_system_Gaussian(M, b, x);

    double D_T=x[0], g0=x[1];

    for(int inu=0; inu<(int)nu.size(); inu++)
        DI_m[inu]-=D_T*DI_G[inu]+g0*DI_gal[inu];

    return {D_T, 0.0, g0};
}

//============================================================================//
// deprojections of DT, y & galaxy
//============================================================================//
vector<double> Distortion_Data::deproject_DTy_gal(vector<double> &DI_m)
{
    // compute temperature and gal projections
    vector<vector<double>> datavecs;
    datavecs.push_back(DI_G);
    datavecs.push_back(DI_Y);
    datavecs.push_back(DI_gal);
    datavecs.push_back(DI_m);

    // solve mini-system
    vector<double> x(3, 0.0), b(3, 0.0);
    ODE_solver_matrix M;
    
    b[0]=avec_Cinv_bvec(datavecs[3], datavecs[0]);
    b[1]=avec_Cinv_bvec(datavecs[3], datavecs[1]);
    b[2]=avec_Cinv_bvec(datavecs[3], datavecs[2]);

    for(int c=0; c<3; c++)
        for(int r=0; r<3; r++)
            M.save_info(3, c, r, avec_Cinv_bvec(datavecs[c], datavecs[r]));

    ODE_Solver_Solve_LA_system_Gaussian(M, b, x);

    double D_T=x[0], y=x[1], g0=x[2];

    for(int inu=0; inu<(int)nu.size(); inu++)
        DI_m[inu]-=D_T*DI_G[inu]+y*DI_Y[inu]+g0*DI_gal[inu];

    return {D_T, y, g0};
}

//============================================================================//
// Class to use FIRAS data
//============================================================================//
FIRAS_Data::FIRAS_Data(double T0) : Distortion_Data()
{
    datafile=Data_DIR+"./FIRAS.dat";
    
    //=========================================================================
    // read eigenmodes
    //=========================================================================
    ifstream ifile  (datafile.c_str());
    string line;
    
    for(int l=0; l<18; l++) getline(ifile, line); // header info
    
    double dum;
    vector<double> dumv;
    do
    {
        ifile >> dum;
        if(!ifile.eof())
        {
            nu.push_back(dum*const_cl/1.0e+9); // cm^-1 --> GHz
            
            ifile >> dum; // skip
            
            ifile >> dum;
            DI.push_back(dum*1.0e+3); // kJy / sr --> Jy / sr
            
            ifile >> dum;
            dumv.push_back(dum*1.0e+3); // kJy / sr --> Jy / sr
            
            ifile >> dum;                 // model for galactic emission
            DI_gal.push_back(dum*1.0e+3); // kJy / sr --> Jy / sr
        }
    }
    while(!ifile.eof());
    
    // init DI_G and DI_Y spectra
    init_DI_G_Y(T0);
    
    // inverse covariance
    vector<double> empty_v(dumv.size(), 0.0);
    iCov.resize(nu.size(), empty_v);
    for(int l=0; l<(int)nu.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
    
    // set value for DI=0;
    vector<double> DI_m=empty_v;
    lnL0=eval_lnLike(DI_m); // ~ 22.5129
    
    output_DI_and_error(Data_DIR+"./FIRAS_converted.dat");
}

FIRAS_Data::~FIRAS_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
vector<double> FIRAS_Data::lnLike(const vector<double> &nu_m,
                                  const vector<double> &DI_m,
                                  bool deproject_gal,
                                  bool deproject_y,
                                  bool show)
{
    vector<double> DI_int=interpolate_on_data(nu_m, DI_m);
    
    // perform deprojections
    vector<double> DTy;
    
    if(!deproject_gal) 
    {
        DTy=deproject_y ? deproject_DTy(DI_int) : deproject_DT(DI_int);
        
        double lnL=eval_lnLike(DI_int);
        if(show) cout << " FIRAS_Data::lnLike : lnL = " << lnL
            << " D_T= " << DTy[0] << " y= " << DTy[1] << endl;
        
        return {lnL, DTy[0], DTy[1]};
    }
    
    else DTy=deproject_y ? deproject_DTy_gal(DI_int) : deproject_DT_gal(DI_int);

    double lnL=eval_lnLike(DI_int);
    if(show) cout << " FIRAS_Data::lnLike : lnL = " << lnL
                  << " D_T= " << DTy[0] << " y= " << DTy[1] << " g0= " << DTy[2] << endl;

    return {lnL, DTy[0], DTy[1], DTy[2]};
}

//============================================================================//
// Class to use PIXIE data
//----------------------------------------------------------------------------//
// Comment: DI_err == 2 Jy/sr should give roughly 2 sigma for mu = 10^-8
//============================================================================//
PIXIE_Data::PIXIE_Data(double T0, double DI_err) : Distortion_Data()
{
    double numin=30.0, Dnu=15.0, nu_max=1000.0, nuv=numin;
    int nnu=1;
    
    do
    {
        nnu++;
        nuv+=Dnu;
    }
    while(nuv+Dnu<=nu_max);
    
    init_xarr(30.0, nuv, nu, nnu, 0, 0);
    
    // means of measurement
    vector<double> empty_v(nu.size(), 0.0);
    DI=empty_v;
    
    // init DI_G and DI_Y spectra
    init_DI_G_Y(T0);
    
    // inverse covariance
    iCov.resize(nu.size(), empty_v);
    for(int l=0; l<(int)nu.size(); l++) iCov[l][l]=1.0/DI_err/DI_err;
    
    // set value for DI=0;
    vector<double> DI_m=empty_v;
    lnL0=eval_lnLike(DI_m); // == 0
    
    //output_DI_and_error(Data_DIR+"./PIXIE_converted.dat");
}

PIXIE_Data::~PIXIE_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
vector<double> PIXIE_Data::lnLike(const vector<double> &nu_m,
                                  const vector<double> &DI_m,
                                  bool deproject_y,
                                  bool show)
{
    vector<double> DI_int=interpolate_on_data(nu_m, DI_m);
    
    // perform deprojections
    vector<double> DTy=deproject_y ? deproject_DTy(DI_int) : deproject_DT(DI_int);

    double lnL=eval_lnLike(DI_int);
    if(show) cout << " PIXIE_Data::lnLike : lnL = " << lnL
                  << " D_T= " << DTy[0] << " y= " << DTy[1] << endl;
                  
    return {lnL, DTy[0], DTy[1]};
}

//============================================================================//
// Class to use ARCADE data
//============================================================================//
ARCADE_Data::ARCADE_Data(bool upper_limit) : Distortion_Data()
{
    datafile=Data_DIR+"./ARCADE.dat";
    this->upper_limit=upper_limit;
    lnL0=0.0;

    //=========================================================================
    // read eigenmodes
    //=========================================================================
    ifstream ifile  (datafile.c_str());
    string line;
    
    for(int l=0; l<4; l++) getline(ifile, line); // header info
    
    double dum;
    vector<double> dumv;
    do
    {
        ifile >> dum;
        if(!ifile.eof())
        {
            nu.push_back(dum);
            
            ifile >> dum;
            DI.push_back((dum-2.7255)*fac_DT2DI*pow(nu.back(), 2));
            
            ifile >> dum;
            dumv.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
        }
    }
    while(!ifile.eof());
    
    // inverse covariance
    vector<double> empty_v(nu.size(), 0.0);
    iCov.resize(nu.size(), empty_v);
    for(int l=0; l<(int)nu.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
    
    // set value for DI=0;
    vector<double> DI_m=empty_v;
    
    // evaluation for best-fit ARCADE + DOWEL model:
    // A (nu/nu0)^-g with nu0=1GHz, A=1.2516, g=2.5575
    double A=1.2304, g=2.55495;
    for(int l=0; l<(int)nu.size(); l++)
        DI_m[l]=fac_DT2DI*A*pow(nu[l], 2.0-g);
    
    lnL0=lnLike(nu, DI_m, 0); // 0.138239 or 0.28826

    //output_DI_and_error(Data_DIR+"./ARCADE_converted.dat");
}

ARCADE_Data::~ARCADE_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
double ARCADE_Data::lnLike(const vector<double> &nu_m,
                           const vector<double> &DI_m,
                           bool show)
{
    vector<double> DI_int=interpolate_on_data(nu_m, DI_m);
    
    // add irreduceable radio background [e.g, Acharya & Chluba, 2023]
    for(int inu=0; inu<(int)nu.size(); inu++)
        DI_int[inu]+=0.23*pow(nu[inu], -2.7) * pow(nu[inu], 2) * fac_DT2DI;
          
    double lnL=(upper_limit ? eval_lnLike_uplim(DI_int) : eval_lnLike(DI_int));
    if(show)
    {
        if(upper_limit) cout << " ARCADE_Data::lnLike-lim: lnL = " << lnL << endl;
        else cout << " ARCADE_Data::lnLike-det: lnL = " << lnL << endl;
    }

    return lnL;
}

//============================================================================//
// Class to use LLFSS data
//============================================================================//
LLFSS_Data::LLFSS_Data(bool upper_limit) : Distortion_Data()
{
    datafile=Data_DIR+"./Dowell.dat";
    this->upper_limit=upper_limit;
    lnL0=0.0;
    
    //=========================================================================
    // read eigenmodes
    //=========================================================================
    ifstream ifile  (datafile.c_str());
    string line;
    
    for(int l=0; l<4; l++) getline(ifile, line); // header info

    double dum;
    vector<double> dumv;
    do
    {
        ifile >> dum;
        if(!ifile.eof())
        {
            nu.push_back(dum);
            
            ifile >> dum;
            DI.push_back((dum-2.7255)*fac_DT2DI*pow(nu.back(), 2));
            
            ifile >> dum;
            dumv.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
        }
    }
    while(!ifile.eof());
    
    // inverse covariance
    vector<double> empty_v(nu.size(), 0.0);
    iCov.resize(nu.size(), empty_v);
    for(int l=0; l<(int)nu.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
    
    // set value for DI=0;
    vector<double> DI_m=empty_v;
    
    // evaluation for best-fit ARCADE + DOWEL model:
    // A (nu/nu0)^-g with nu0=1GHz, A=1.2516, g=2.5575
    double A=1.2304, g=2.55495;
    for(int l=0; l<(int)nu.size(); l++)
        DI_m[l]=fac_DT2DI*A*pow(nu[l], 2.0-g);
   
    lnL0=lnLike(nu, DI_m, 0); // 2.81994 or 4.73537

    //output_DI_and_error(Data_DIR+"./Dowell_converted.dat");
}

LLFSS_Data::~LLFSS_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
double LLFSS_Data::lnLike(const vector<double> &nu_m,
                          const vector<double> &DI_m,
                          bool show)
{
    vector<double> DI_int=interpolate_on_data(nu_m, DI_m);
    
    // add irreduceable radio background [e.g, Acharya & Chluba, 2023]
    for(int inu=0; inu<(int)nu.size(); inu++)
        DI_int[inu]+=0.23*pow(nu[inu], -2.7) * pow(nu[inu], 2) * fac_DT2DI;

    double lnL=(upper_limit ? eval_lnLike_uplim(DI_int) : eval_lnLike(DI_int));
    if(show)
    {
        if(upper_limit) cout << " LLFSS_Data::lnLike-lim: lnL = " << lnL << endl;
        else cout << " LLFSS_Data::lnLike-det: lnL = " << lnL << endl;
    }
    
    return lnL;
}

//============================================================================//
// Likelihood evaluation 21cm (EDGES) data (just one point at z=18)
//============================================================================//
EDGES_Data::EDGES_Data(bool upper_limit)
{
//    nu.push_back(18.0); // use as redshift array here
//    DI.push_back(-500.0); DI.push_back(1.0/pow(200.0, 2));
}

double EDGES_Data::lnLike(vector<double> z_m,
                          vector<double> DTb_m,
                          bool show)
{
    if(z_m.size()==0) return 0.0;
    
    double lnL=0.0;
    int npol=4, istart=0;
    double dy, dT=0.0;

    if(z_m[0]>z_m[1])
    {
        std::reverse(z_m.begin(),z_m.end());
        std::reverse(DTb_m.begin(),DTb_m.end());
    }

    // interpolate solution at z=18.0
    if(18.0>z_m[0] && 18.0<z_m.back())
            polint_JC(&z_m[0], &DTb_m[0], z_m.size(), 18.0,
                      istart, npol, &dT, &dy);
    
    // measurement values
    double dTbEDGES=-500.0;
    double dTbEDGES_error=200.0;
    double dTbfid=-84.0;
    double dTbfid_error=84.0;
    
    if(dT<dTbEDGES)
    {
        lnL=0.5*((dT-dTbEDGES)/dTbEDGES_error)*((dT-dTbEDGES)/dTbEDGES_error);
    }
    else if(dT>dTbfid)
    {
        lnL=0.5*((dT-dTbfid)/dTbfid_error)*((dT-dTbfid)/dTbfid_error);
    }

    if(show) cout << " EDGES_Data::lnLike : lnL = " << lnL << endl;

    return lnL;
}

//============================================================================//
//============================================================================//
