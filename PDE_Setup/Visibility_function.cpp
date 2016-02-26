//==================================================================================================
//
// Purpose: compute approximations for the distortion visibility function following
// Chluba 2014, MNRAS, 440, 2544, ArXiv:1312.6030
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: Oct  2013
// last modification   : June 2015
//
//==================================================================================================

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Cosmos.h"
#include "Gaunt_factors.h"
#include "define_PDE.h"
#include "Integration_routines.h"
#include "compute_Te.h"

using namespace std;



//==============================================================================================
// output critical frequency
//==============================================================================================
/*    fname=path+"xc.all"+exten;
 ofstream xc_file;
 xc_file.open(fname.c_str());
 xc_file.precision(16);
 cout << fname << endl;
 output_xc_functions(xc_file, 5e+7, 5e+4, cosm);
 xc_file.close();
 //exit(0);
 */
//==============================================================================================
// output Imu-integral
//==============================================================================================
/*    fname=path+"Imu.nr"+exten;
 ofstream xc_file;
 xc_file.open(fname.c_str());
 xc_file.precision(16);
 cout << fname << endl;
 output_Imu_integral(xc_file, 5e+7, 5e+4, cosm);
 xc_file.close();
 //    exit(0);
 */

//    cout << cosm.Get_O_r() << " " << cosm.Get_H0() << endl;

//==============================================================================================
// output visibility
//==============================================================================================
/*    fname=path+"Vis.nr_no_match.DC_IV"+exten;
 //fname=path+"Vis.nr_match.w_dxc_term"+exten;
 //fname=path+"Vis.nr_match.DK"+exten;
 //fname=path+"Vis.nr_match.DK.w_dxc_term"+exten;
 ofstream xc_file;
 xc_file.open(fname.c_str());
 xc_file.precision(16);
 cout << fname << endl;
 output_tau_mu_functions(xc_file, 1e+7, 5e+4, cosm);
 xc_file.close();
 exit(0);
 */
//==============================================================================================
// output Imu-integral
/*    //==============================================================================================
 fname=path+"A_norm"+exten;
 ofstream xc_file;
 xc_file.open(fname.c_str());
 xc_file.precision(16);
 cout << fname << endl;
 output_Normalization_constant(xc_file, 5e+7, 5e+4, cosm);
 xc_file.close();
 exit(0);
 */

//==================================================================================================
//==================================================================================================




