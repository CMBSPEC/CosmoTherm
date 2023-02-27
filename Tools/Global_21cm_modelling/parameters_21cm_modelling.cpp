//========================================================================================
// Author: Jiten Dhandha
// Last modification: August 2021
//========================================================================================

//STANDARD LIBRARIES
#include<vector>
using namespace std;

//TOOLS
#include "routines.h"

//COSMOTHERM LIBRARIES
#include "parameters_21cm_modelling.h"

string RF21cm_datapathA=(string)THERMALIZEPATH+"./Tools/Global_21cm_modelling/Data/";
string RF_dF_file=RF21cm_datapathA+"./dFcoll_dz.dat";

//========================================================================================
// Functions to set global variable and access it
//========================================================================================

Pars21cm Vars21cm;
void set_21cm_parameters(const Pars21cm &Input21cm){ Vars21cm=Input21cm; }
const Pars21cm& get_21cm_parameters(){ return Vars21cm; }

//========================================================================================
// Function for dFcoll/dz where Fcoll = fraction of matter collapsed in haloes
//========================================================================================
// The data for dFcoll/dz is stored in a .dat file which is calculated using a python script
// that uses the COLOSSUS library. The assumptions for calculating Fcoll and the cosmology
// under which the calculated data is valid can be found in the python script. The python
// script can also be easily modified to study other cosmologies.
// Once the data is made, it is read and a cubic spline is calculated from it.
//========================================================================================

//========================================================================================
//This vector is single-member and stores the index of the spline corresponding to dFcoll/dz
//========================================================================================
vector<int> dFcoll_dz_spline_index;

//========================================================================================
double dFcoll_dz(double z)
{
    double dFcoll_dz=0.0;

    //If reionization is turned off, no star formation => dFcoll/dz = 0
    //The data for dFcoll/dz is only used starting z=50 (beyond which point, it is practically 0)
    if(get_21cm_parameters().reion && z<50.0)
    {
        //Reading data if it's the first time evaluating
        if(dFcoll_dz_spline_index.empty())  
            load_data_from_file(RF_dF_file, 2,
                                dFcoll_dz_spline_index,
                                false,false);

        dFcoll_dz = calc_spline_JC(z,dFcoll_dz_spline_index[0],"_");
    }        
    
    return dFcoll_dz;  
}

//========================================================================================
//========================================================================================
