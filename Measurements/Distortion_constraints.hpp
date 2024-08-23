//============================================================================//
// Author: JC (Aug 2024)
// Last modification: Aug 2023
// University of Manchester
// All rights reserved.
//============================================================================//
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <functional>

#include "routines.h"

//============================================================================//
// Class for using distortion constraints data
//============================================================================//
class Distortion_Constraints_Data
{
private:

protected:
    string datafile;
    double Drho_rho_meas;

    vector<double> lza;        // redshifts
    vector<double> lDrho_rho; // allowed change of the initial energy density
    
    double J_bb(double z);

public:

    Distortion_Constraints_Data(string fname, double Drho_rho_meas);
    ~Distortion_Constraints_Data();
    
    double Get_Drho_rho_meas();          // assumed measured Drho_rho
    double Get_zmax();                   // highest computed redshift
    double Drho_rho_lim(double z);       // limit on initial Drho_rho at z
    double Drho_rho_CMB_lim(double z);   // limit on Drho_rho_CMB at z

    void output_Drho_rho(string fname);
};

/*
//============================================================================//
// Class to use FIRAS constraints
//============================================================================//
class FIRAS_Constraint_small : public Distortion_Constraints_Data
{
private:
    const double Drho_rho_meas=6.0e-5;
    const string fname="FIRAS_small.dat";
        
public:

    FIRAS_Constraint_small() : Distortion_Constraints_Data(fname, Drho_rho_meas) {}
    ~FIRAS_Constraint_small(){}
};

class FIRAS_Constraint_exact : public Distortion_Constraints_Data
{
private:
    const double Drho_rho_meas=6.0e-5;
    const string fname="FIRAS_exact.dat";
    
public:

    FIRAS_Constraint_exact() : Distortion_Constraints_Data(fname, Drho_rho_meas){}
    ~FIRAS_Constraint_exact(){}
};

//============================================================================//
// Class to use PIXIE constraints
//============================================================================//
class PIXIE_Constraint_small : public Distortion_Constraints_Data
{
private:
    const double Drho_rho_meas=1.0e-8;
    const string fname="PIXIE_small.dat";
        
public:

    PIXIE_Constraint_small() : Distortion_Constraints_Data(fname, Drho_rho_meas) {}
    ~PIXIE_Constraint_small(){}
};

class PIXIE_Constraint_exact : public Distortion_Constraints_Data
{
private:
    const double Drho_rho_meas=1.0e-8;
    const string fname="PIXIE_exact.dat";
    
public:

    PIXIE_Constraint_exact() : Distortion_Constraints_Data(fname, Drho_rho_meas){}
    ~PIXIE_Constraint_exact(){}
};
*/
//============================================================================//
//============================================================================//
