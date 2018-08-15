//===========================================================================================
// Author: Jens Chluba
// First implementation: August 2018
//===========================================================================================

//===========================================================================================
// This simple module to add reionization
//===========================================================================================

#include <cmath>
#include <iostream>
#include <cstdlib>

#include "Recfast++.h"
#include "cosmology.Recfast.h"
#include "evalode.Recfast.h"
#include "DM_annihilation_decay.Recfast.h"
#include "Reionization.Recfast.h"

using namespace std;
using namespace RECFAST_physical_constants; // defined in constants.Recfast.h
using namespace Recfastpp_Cosmology;        // defined in cosmology.Recfast.h

//===========================================================================================
// evaluation of ODE terms from reionization
//===========================================================================================
void evaluate_reionization_terms(double z, double Hz,
                                 double xp, double xHep,
                                 double CHe, double CH,
                                 double fvec[])
{
    RecPars Rec=Get_evalode_Vars();

    //=======================================================================================
    // using similar methods as for DM decay and annihilation
    //=======================================================================================
    double Hz_fac=H_z(Rec.z_reion)/Hz;
    //double Fcal=pow((1.0+z)/(1.0+Rec.z_reion), Rec.pow) * Hz_fac;
    double Fcal=pow((1.0+z)/(1.0+Rec.z_reion), 0.4) * Hz_fac
               *exp( -0.12*(pow((1.0+z)/(1.0+Rec.z_reion), 4.0)-1.0));
    
    double dE_dz= -Rec.f_reion*Fcal;                             // '-' from trans. dt --> dz

    //=======================================================================================
    // add corresponding terms
    //=======================================================================================
    evaluate_ionization_heating_excitation_terms(z, Hz, xp, xHep, CHe, CH, dE_dz, fvec);

    return;
}

//===========================================================================================
//===========================================================================================

