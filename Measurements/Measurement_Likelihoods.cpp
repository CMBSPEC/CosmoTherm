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
    lnL0=0.0;
}

Distortion_Data::~Distortion_Data()
{
    nu.clear();
    DI.clear();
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
              << 1.0/sqrt(iCov[inu][inu]) << endl;
    
    ofile.close();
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

    return lnL;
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
            
            ifile >> dum; // skip
        }
    }
    while(!ifile.eof());
    
    // temperature shift spectrum
    DI_G=nu;
    for(int inu=0; inu<(int)nu.size(); inu++)
    {
        double x=nu[inu]*1.0e+9*const_h_kb/T0;
        DI_G[inu]=2.0*const_h/const_cl/const_cl*pow(nu[inu]*1.0e+9, 3)
                     *x*exp(-x)/pow(one_minus_exp_mx(x), 2) * 1.0e+23;
    }
    
    // inverse covariance
    vector<double> empty_v(dumv.size(), 0.0);
    iCov.resize(nu.size(), empty_v);
    for(int l=0; l<(int)nu.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
    
    // set value for DI=0;
    vector<double> DI_m=empty_v;
    lnL0=eval_lnLike(DI_m);
    
    //output_DI_and_error(Data_DIR+"./FIRAS_converted.dat");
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
          
    // compute temperature projection
    double G2=0.0, D_T=0.0;
    for(int c=0; c<(int)nu.size(); c++)
        for(int r=0; r<(int)nu.size(); r++)
        {
            G2 +=DI_G  [c]*iCov[c][r]*DI_G[r];
            D_T+=DI_int[c]*iCov[c][r]*DI_G[r];
        }
    D_T/=G2;
    
    for(int inu=0; inu<(int)nu.size(); inu++) DI_int[inu]-=D_T*DI_G[inu];

    double lnL=eval_lnLike(DI_int);
    cout << " FIRAS_Data::lnLike : lnL = " << lnL << " D_T= " << D_T << endl;

    return lnL;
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
    
    // temperature shift spectrum
    DI_G=nu;
    for(int inu=0; inu<(int)nu.size(); inu++)
    {
        double x=nu[inu]*1.0e+9*const_h_kb/T0;
        DI_G[inu]=2.0*const_h/const_cl/const_cl*pow(nu[inu]*1.0e+9, 3)
                     *x*exp(-x)/pow(one_minus_exp_mx(x), 2) * 1.0e+23;
    }
    
    // inverse covariance
    iCov.resize(nu.size(), empty_v);
    for(int l=0; l<(int)nu.size(); l++) iCov[l][l]=1.0/DI_err/DI_err;
    
    // set value for DI=0;
    vector<double> DI_m(nu.size(), 0.0);
    lnL0=eval_lnLike(DI_m);
    
    //output_DI_and_error(Data_DIR+"./PIXIE_converted.dat");
}

PIXIE_Data::~PIXIE_Data() {}

//============================================================================//
// Likelihood evaluation
//============================================================================//
double PIXIE_Data::lnLike(const vector<double> &nu_m, const vector<double> &DI_m)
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
          
    // compute temperature projection
    double G2=0.0, D_T=0.0;
    for(int c=0; c<(int)nu.size(); c++)
        for(int r=0; r<(int)nu.size(); r++)
        {
            G2 +=DI_G  [c]*iCov[c][r]*DI_G[r];
            D_T+=DI_int[c]*iCov[c][r]*DI_G[r];
        }
    D_T/=G2;
    
    for(int inu=0; inu<(int)nu.size(); inu++) DI_int[inu]-=D_T*DI_G[inu];

    double lnL=eval_lnLike(DI_int);
    cout << " PIXIE_Data::lnLike : lnL = " << lnL << " D_T= " << D_T << endl;
    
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
            DI.push_back((dum-2.7255)*fac_DT2DI*pow(nu.back(), 2));
            
            ifile >> dum;
            dumv.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
        }
    }
    while(!ifile.eof());
    
    // inverse covariance
    iCov.resize(dumv.size(), vector<double> (dumv.size(), 0.0));
    for(int l=0; l<(int)dumv.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
    
    // set value for DI=0;
    vector<double> DI_m(DI.size(), 0.0);
    lnL0=eval_lnLike(DI_m);

    //output_DI_and_error(Data_DIR+"./ARCADE_converted.dat");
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
        DI_int[inu]+=0.23*pow(nu[inu], -2.7) * pow(nu[inu], 2) * fac_DT2DI;
    }
          
    double lnL=(upper_limit ? eval_lnLike_uplim(DI_int) : eval_lnLike(DI_int));
    cout << " ARCADE_Data::lnLike : lnL = " << lnL << endl;
    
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
            DI.push_back((dum-2.7255)*fac_DT2DI*pow(nu.back(), 2));
            
            ifile >> dum;
            dumv.push_back(dum*fac_DT2DI*pow(nu.back(), 2));
        }
    }
    while(!ifile.eof());
    
    // inverse covariance
    iCov.resize(dumv.size(), vector<double> (dumv.size(), 0.0));
    for(int l=0; l<(int)dumv.size(); l++) iCov[l][l]=1.0/dumv[l]/dumv[l];
    
    // set value for DI=0;
    vector<double> DI_m(DI.size(), 0.0);
    lnL0=(upper_limit ? eval_lnLike_uplim(DI_m) : eval_lnLike(DI_m));

    //output_DI_and_error(Data_DIR+"./Dowell_converted.dat");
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
        DI_int[inu]+=0.23*pow(nu[inu], -2.7) * pow(nu[inu], 2) * fac_DT2DI;
    }
          
    double lnL=(upper_limit ? eval_lnLike_uplim(DI_int) : eval_lnLike(DI_int));
    cout << " LLFSS_Data::lnLike : lnL = " << lnL << endl;
    
    return lnL;
}

/*
 //============================================================================//
 // Likelihood evaluation 21cm (EDGES) data (just one point at z=18)
 //============================================================================//

 double EDGES_lnLike()
 {
     string datafile="outputs/PDE/Global_21cm_modelling.soft_heat.dat";
     //this->upper_limit=upper_limit;
     
     vector<double> z_21cm;
     vector<double> dTb;
     double val,z,dT,dTbEDGES,dTbEDGES_error,dTbfid,dTbfid_error,chi2,lnlike;
     int i,j;
     
     dTbEDGES=-500.0;
     dTbEDGES_error=200.0;
     dTbfid=-84.0;
     dTbfid_error=84.0;
     
     //=========================================================================
     // read 21 cm output file
     //=========================================================================
     
     ifstream ifile  (datafile.c_str());
     
     if(ifile.is_open())
     {
       
         file_content Gfc;
         parser_read_file(datafile, Gfc);
         vector<double> dum;

         for(i=0; i<(int)Gfc.lines.size(); i++)
         {
             istringstream iss(Gfc.lines[i].substr(0));
             
             iss >> val;
             z_21cm.push_back(val);
          //   printf("%d %lf\n",l,val);
             // convert all remaining entries
             dum.clear();
             do
             {
                 iss >> val;
                 if(!iss.eof()) dum.push_back(val);
             }
             while(!iss.eof());

             dTb.push_back(dum[dum.size()-7]);
          //  printf("%d %lf %lf %lf\n",i,z_21cm[i],dum[dum.size()-7],dTb[i]);
         }
     
         parser_free(Gfc);
         
     }
         
     //=========================================================================
     // Pick out dTb at z=18 for EDGES
     //=========================================================================
         
         for(int j=0;j<i;j++)
         {
             if((z_21cm[j]>18.0)&&(z_21cm[j+1]<18.0))
             {
                 z=z_21cm[j];
                 dT=dTb[j];
                 break;
             }
           
         }
         
     //    printf("%lf %lf\n",z,dT);
         
         if(dT<dTbEDGES)
         {
             chi2=((dT-dTbEDGES)/dTbEDGES_error)*((dT-dTbEDGES)/dTbEDGES_error);
         }
         else if(dT>dTbfid)
         {
             chi2=((dT-dTbfid)/dTbfid_error)*((dT-dTbfid)/dTbfid_error);
         }
         else
         {
             chi2=1.0;
         }
      
     lnlike=0.5*chi2;
 //    printf("%lf %lf\n",chi2,lnlike);
     
     cout << " EDGES_Data::lnLike : lnL = " << lnlike << endl;
     
     return lnlike;
 }



 */
//============================================================================//
//============================================================================//
