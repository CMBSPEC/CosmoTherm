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
#include "Eigenmode_functions.hpp"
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
    zXe.clear(); Xe.clear();
}

//============================================================================//
void Xe_PCA_basis::init(string config_dir)
{
    datadir=config_dir;

    ifstream ifile  ((config_dir+"./Xe_PCA_Info.dat").c_str());
    ifstream ifileXe((config_dir+"./Xi_ref_reion.dat").c_str());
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

    // read reference recombination history
    double dum;
    ifileXe >> dum;
    do
    {
        zXe.push_back(dum);
        ifileXe >> dum;
        Xe.push_back(dum);
        getline(ifileXe, line); // get rest of line
        ifileXe >> dum; // if eof is reached the loop stops
    } while (!ifileXe.eof());
    
    // compute simple norm
    Normfac.resize(mumax+1);
    for(int imu=1; imu<=mumax; imu++)
    {
        Normfac[imu]=dot(Get_Ei(imu), Get_Ei(imu));
    }

    output_Ei("./Xe_PCA_modes.dat");
    
    ifile.close();
    ifileXe.close();
    
    throw_error("Xe_PCA_basis", "not working yet", 1);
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
vector<double> Xe_PCA_basis::convert(const vector<double> &Xe)
{
    vector<double> mu_proj(mumax+1, 0.0);

/*    bool show_result=1;
    
    double zc=100.0;
    for(int iz=0; iz<Get_nz_ref(); iz++)
    {
    }
*/
    return mu_proj;
}

//============================================================================//
//============================================================================//
