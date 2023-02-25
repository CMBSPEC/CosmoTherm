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
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Measurement_Likelihoods.hpp"

//============================================================================//
// select data directory
//============================================================================//
string Data_DIR="./Measurements/";

using namespace std;

//============================================================================//
// Class for using distortion data
//============================================================================//
Distortion_Data::Distortion_Data()
{
    // nu in GHz
    fac_DT2DI=2.0*const_kB/const_cl/const_cl* 1.0e+18 * 1.0e+23;
}

Distortion_Data::~Distortion_Data()
{
    nu.clear();
    DI.clear();
    iCov.clear();
}

//============================================================================//
// Class to use FIRAS data
//============================================================================//
FIRAS_Data::FIRAS_Data() : Distortion_Data()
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
            
            ifile >> dum; // skip
        }
    }
    while(!ifile.eof());
    
    for(int l=0; l<(int)dumv.size(); l++) cout << nu[l] << endl;
    
    // inverse covariance
    iCov.resize(dumv.size(), vector<double> (dumv.size(), 0.0));
    for(int l=0; l<(int)dumv.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
}

FIRAS_Data::~FIRAS_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
double FIRAS_Data::lnLike(const vector<double> &nu_m, const vector<double> &DI_m)
{
    int npol=4, istart=0;
    double dy;
    vector<double> DI_int(nu.size(), 0.0);

    for(int inu=0; inu<(int)nu.size(); inu++)
    {
        if(nu[inu]>=nu_m[0] && nu[inu]<=nu_m.back())
            polint_JC(&nu_m[0], &DI_m[0], nu_m.size(), nu[inu],
                      istart, npol,
                      &DI_int[inu], &dy);
    }
          
    double lnL=0.0;
    for(int c=0; c<(int)iCov.size(); c++)
        for(int r=0; r<(int)iCov.size(); r++)
            lnL+=(DI_int[c]-DI[c])*iCov[c][r]*(DI_int[r]-DI[r])/2.0;
    
    return lnL;
}

//============================================================================//
// Class to use ARCADE data
//============================================================================//
ARCADE_Data::ARCADE_Data(bool upper_limit) : Distortion_Data()
{
    datafile=Data_DIR+"./ARCADE.dat";
    this->upper_limit=upper_limit;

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
            DI.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
            
            ifile >> dum;
            dumv.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
        }
    }
    while(!ifile.eof());
    
    // inverse covariance
    iCov.resize(dumv.size(), vector<double> (dumv.size(), 0.0));
    for(int l=0; l<(int)dumv.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
}

ARCADE_Data::~ARCADE_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
double ARCADE_Data::lnLike(const vector<double> &nu_m, const vector<double> &DI_m)
{
    int npol=4, istart=0;
    double dy;
    vector<double> DI_int(nu.size(), 0.0);

    for(int inu=0; inu<(int)nu.size(); inu++)
    {
        if(nu[inu]>=nu_m[0] && nu[inu]<=nu_m.back())
            polint_JC(&nu_m[0], &DI_m[0], nu_m.size(), nu[inu],
                      istart, npol,
                      &DI_int[inu], &dy);
        
        // add irreduceable radio background [e.g, Acharya & Chluba, 2023]
        DI_int[inu]+=0.23*pow(nu[inu], -2.7) * pow(nu.back(), 2) * fac_DT2DI;
    }
          
    double lnL=0.0;
    for(int c=0; c<(int)iCov.size(); c++)
        for(int r=0; r<(int)iCov.size(); r++)
            if(upper_limit && DI_int[r]-DI[r]>0.0)
                lnL+=(DI_int[c]-DI[c])*iCov[c][r]*(DI_int[r]-DI[r])/2.0;
            else lnL+=(DI_int[c]-DI[c])*iCov[c][r]*(DI_int[r]-DI[r])/2.0;

    return lnL;
}

//============================================================================//
// Class to use LLFSS data
//============================================================================//
LLFSS_Data::LLFSS_Data(bool upper_limit) : Distortion_Data()
{
    datafile=Data_DIR+"./Dowell.dat";
    this->upper_limit=upper_limit;
    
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
            DI.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
            
            ifile >> dum;
            dumv.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
        }
    }
    while(!ifile.eof());
    
    // inverse covariance
    iCov.resize(dumv.size(), vector<double> (dumv.size(), 0.0));
    for(int l=0; l<(int)dumv.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
}

LLFSS_Data::~LLFSS_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
double LLFSS_Data::lnLike(const vector<double> &nu_m, const vector<double> &DI_m)
{
    int npol=4, istart=0;
    double dy;
    vector<double> DI_int(nu.size(), 0.0);

    for(int inu=0; inu<(int)nu.size(); inu++)
    {
        if(nu[inu]>=nu_m[0] && nu[inu]<=nu_m.back())
            polint_JC(&nu_m[0], &DI_m[0], nu_m.size(), nu[inu],
                      istart, npol,
                      &DI_int[inu], &dy);
        
        // add irreduceable radio background [e.g, Acharya & Chluba, 2023]
        DI_int[inu]+=0.23*pow(nu[inu], -2.7) * pow(nu.back(), 2) * fac_DT2DI;
    }
          
    double lnL=0.0;
    for(int c=0; c<(int)iCov.size(); c++)
        for(int r=0; r<(int)iCov.size(); r++)
            if(upper_limit && DI_int[r]-DI[r]>0.0)
                lnL+=(DI_int[c]-DI[c])*iCov[c][r]*(DI_int[r]-DI[r])/2.0;
    
            else lnL+=(DI_int[c]-DI[c])*iCov[c][r]*(DI_int[r]-DI[r])/2.0;

    return lnL;
}

//============================================================================//
//============================================================================//
