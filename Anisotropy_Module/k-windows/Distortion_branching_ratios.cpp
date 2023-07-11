//==================================================================================================
//
// Computation of various distortion energy branching ratios. This is based on
// http://arxiv.org/abs/1603.02496 and http://arxiv.org/abs/1306.5751
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: July 2023
// last modification   : July 2023
//
//==================================================================================================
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
#include "Distortion_branching_ratios.h"

using namespace std;

//==================================================================================================
// classes for energy branching ratios
//==================================================================================================
template <class T>
void output_JX_all(T Method, string fname, int nz)
{
    vector<double> za;
    init_xarr(Method.Get_y_range()[0], Method.Get_T_range()[1], za, nz, 1, 0);

    ofstream ofile(fname.c_str());
    ofile.precision(10);
    
    for(int iz=0; iz<nz; iz++)
    {
        double z=za[iz];
        ofile << z << " "
              << Method.Jy_func(z) << " "
              << Method.Jmu_func(z) << " "
              << Method.JT_func(z) << endl;
    }
    
    ofile.close();
}

//==================================================================================================
void JX_functions_Method_A::output_JX(string fname, int nz)
{ output_JX_all(*this, fname, nz); }

//==================================================================================================
void JX_functions_Method_B::output_JX(string fname, int nz)
{ output_JX_all(*this, fname, nz); }

//==================================================================================================
double JX_functions_Method_C::Jy_func (double z)
{ return (z>=z_yl ? 1.0/(1.0+pow((1.0+z)/6.0e+4, 2.58)) : 0.0); }

double JX_functions_Method_C::Jmu_func(double z)
{ return  (z>=z_ml ? J_bb(z)*(1.0-exp(-pow((1.0+z)/5.8e+4, 1.88))) : 0.0); }

double JX_functions_Method_C::JT_func(double z)
{ return  (z>=z_ml ? 1.0-J_bb(z) : 0.0); }

void JX_functions_Method_C::output_JX(string fname, int nz)
{ output_JX_all(*this, fname, nz); }

//==================================================================================================
double JX_functions_Method_D::Jy_func (double z)
{ return (z>=z_yl ? 1.0/(1.0+pow((1.0+z)/6.0e+4, 2.58)) : 0.0); }

double JX_functions_Method_D::Jmu_func(double z)
{ return  (z>=z_ml ? J_bb(z)*(1.0-Jy_func(z)) : 0.0); }

double JX_functions_Method_D::JT_func(double z)
{ return  (z>=z_ml ? 1.0-Jy_func(z)-Jmu_func(z) : 0.0); }

void JX_functions_Method_D::output_JX(string fname, int nz)
{ output_JX_all(*this, fname, nz); }

//==================================================================================================
string JX_DIR="./Anisotropy_Module/k-windows/JX_data_30_1000_15/";

JX_functions_Method_PCA::JX_functions_Method_PCA() : JX_functions_base()
{
    npol=4;
    istart=0;
    
    //=========================================================================
    // read eigenmodes
    //=========================================================================
    ifstream ifile  ((JX_DIR+"./JXz.dat").c_str());
    string line;

    getline(ifile, line); // header info
    getline(ifile, line); // header info
    getline(ifile, line); // header info

    ifile >> nz;
    getline(ifile, line); // to reach end of line [for whatever reason...]

    getline(ifile, line); // header info

    za.resize(nz, 0.0);
    Jya.resize(nz, 0.0); Jmua.resize(nz, 0.0); JTa.resize(nz, 0.0);
    for(int iz=0; iz<nz; iz++)
    {
        ifile >> za[iz];
        ifile >> Jya[iz];
        ifile >> Jmua[iz];
        ifile >> JTa[iz];
    }
    
    ifile.close();
    
    z_yl=za[0]; z_yu=za.back();
    z_ml=za[0]; z_mu=za.back();
    z_Tl=za[0]; z_Tu=za.back();
}

JX_functions_Method_PCA::~JX_functions_Method_PCA()
{
    za.clear(); Jya.clear(); Jmua.clear(); JTa.clear();
}

// interpolate JX functions
double JX_functions_Method_PCA::Jy_func(double z)
{
    if(!(z>=z_yl && z<=z_yu)) return 0.0;
    
    double y, dy;
    polint_JC(&za[0], &Jya[0], nz, z, istart, npol, &y, &dy);

    return y;
}

double JX_functions_Method_PCA::Jmu_func(double z)
{
    if(!(z>=z_ml && z<=z_mu)) return 0.0;
    
    double y, dy;
    polint_JC(&za[0], &Jmua[0], nz, z, istart, npol, &y, &dy);

    return max(y, 0.0); // at low z, negative window probably due to numerics... [JC]
}

double JX_functions_Method_PCA::JT_func(double z)
{
    if(!(z>=z_Tl && z<=z_Tu)) return 0.0;
    
    double y, dy;
    polint_JC(&za[0], &JTa[0], nz, z, istart, npol, &y, &dy);

    return y;
}

void JX_functions_Method_PCA::output_JX(string fname, int nz)
{ output_JX_all(*this, fname, nz); }

//==================================================================================================
//==================================================================================================
