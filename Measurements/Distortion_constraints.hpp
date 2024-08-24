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
    
public:

    Distortion_Constraints_Data(string fname, double Drho_rho_meas);
    ~Distortion_Constraints_Data();
    
    double J_bb(double z);
    double J_bb_refined(double z);

    //------------------------------------------------------------------------//
    // limits based on precomputed large distortion data from
    // https://arxiv.org/abs/2005.11325
    //------------------------------------------------------------------------//
    double Get_Drho_rho_meas();          // assumed measured Drho_rho
    double Get_zmax();                   // highest computed redshift
    double Drho_rho_lim(double z);       // limit on initial Drho_rho at z
    double Drho_rho_CMB_lim(double z);   // limit on Drho_rho_CMB at z

    //------------------------------------------------------------------------//
    // limits based on simple distortion visibility functions
    // 'Jbb' is simplest case
    // 'Jbb_refine' used Eq. (13) of https://arxiv.org/abs/1506.06582
    //------------------------------------------------------------------------//
    double Drho_rho_lim_vis(double z, string sel="Jbb");
    double Drho_rho_CMB_lim_vis(double z, string sel="Jbb");

    void output_Drho_rho(string fname);
};

//============================================================================//
//============================================================================//
