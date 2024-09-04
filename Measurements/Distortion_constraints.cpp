//============================================================================//
// Author: JC (Aug 2024)
// Last modification: Aug 2023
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
#include "Distortion_constraints.hpp"

string Data_DIR_SD="./Measurements/Distortion_constraints/";

//============================================================================//
// select data directory
//============================================================================//

using namespace std;

//============================================================================//
// Class for using distortion constraints data
//============================================================================//
Distortion_Constraints_Data::Distortion_Constraints_Data(string fname, 
                                                         double Drho_rho_meas)
{
    datafile=Data_DIR_SD+fname;
    this->Drho_rho_meas=Drho_rho_meas;
    
    //=========================================================================
    // read eigenmodes
    //=========================================================================
    ifstream ifile  (datafile.c_str());
    string line;
    
    double dum;
    vector<double> dumv;
    do
    {
        ifile >> dum;
        if(!ifile.eof())
        {
            lza.push_back(log(dum));
            
            ifile >> dum;
            lDrho_rho.push_back(log(dum));
        }
    }
    while(!ifile.eof());
}

Distortion_Constraints_Data::~Distortion_Constraints_Data()
{
    lza.clear();
    lDrho_rho.clear();
}

//============================================================================//
// approximate visibility function
//============================================================================//
double Distortion_Constraints_Data::J_bb(double z)
{
    double zmu=1.98e+6;
    return exp(-pow(z/zmu, 2.5) );
}

double Distortion_Constraints_Data::J_bb_refined(double z)
{
    double zmu=1.98e+6;
    return 0.983*exp(-pow(z/zmu, 2.5)*(1.0-0.0381*pow(z/zmu, 2.29)));
}

//============================================================================//
// limits based on precomputed large distortion data from
// https://arxiv.org/abs/2005.11325
//============================================================================//
double Distortion_Constraints_Data::Get_zmax()     // highest computed redshift
{ return exp(lza.back()); }

double Distortion_Constraints_Data::Drho_rho_lim(double z)
{
    double lz=log(z);
    
    if(lz<=lza[0]) return Drho_rho_meas/J_bb(z);
    if(lz>lza.back()) return 10.0;
        
    int npol=4, istart=0;
    double y, dy;

    polint_JC(&lza[0], &lDrho_rho[0], lza.size(), lz, istart, npol, &y, &dy);
    
    return exp(y);
}

double Distortion_Constraints_Data::Drho_rho_CMB_lim(double z)
{
    double del=Drho_rho_lim(z);
    
    return del/(1.0+del);
}

//============================================================================//
// limits based on simple distortion visibility functions
// 'Jbb' is simplest case
// 'Jbb_refine' used Eq. (13) of https://arxiv.org/abs/1506.06582
//============================================================================//
double Distortion_Constraints_Data::Drho_rho_lim_vis(double z, string sel)
{
    if(sel=="Jbb") return Drho_rho_meas/J_bb(z);
    if(sel=="Jbb_refined") return Drho_rho_meas/J_bb_refined(z);
    
    throw_error("Distortion_Constraints_Data::Drho_rho_lim_vis", "selection unknown", 2);
    
    return 0.0;
}

double Distortion_Constraints_Data::Drho_rho_CMB_lim_vis(double z, string sel)
{
    double del=Drho_rho_lim_vis(z, sel);
    
    return del/(1.0+del);
}

//============================================================================//
// output data
//============================================================================//
void Distortion_Constraints_Data::output_Drho_rho(string fname)
{
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    
    int np_m=200;
    vector<double> zarr;
    init_xarr(100.0, Get_zmax(), zarr, np_m, 1, 0);

    for(int iz=0; iz<(int)zarr.size(); iz++)
        ofile << zarr[iz] << " "
              << Drho_rho_lim(zarr[iz]) << " "
              << Drho_rho_lim_vis(zarr[iz], "Jbb") << " "
              << Drho_rho_lim_vis(zarr[iz], "Jbb_refined") << " "
              // in terms of CMB energy density
              << Drho_rho_CMB_lim(zarr[iz]) << " "
              << Drho_rho_CMB_lim_vis(zarr[iz], "Jbb") << " "
              << Drho_rho_CMB_lim_vis(zarr[iz], "Jbb_refined") << " "
              << endl;
    
    ofile.close();
}

//============================================================================//
//============================================================================//
