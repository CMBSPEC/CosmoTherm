//==================================================================================================
//
// Purpose: Setup Atomic source term part
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: Nov 2017
// last modification   : Nov 2017
///
//==================================================================================================
#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Cosmos.h"
#include "Atom.h"
#include "define_PDE_Atomic_Source_term.h"
#include "Atomic_Source_term.h"

using namespace std;

//==================================================================================================
// Gobal variables
//==================================================================================================
bool Atoms_are_initialized=0;
Gas_of_Atoms HIA, HeIIA;

// workspace for LA routine
Sparse_Matrix MatHI;
Sparse_Matrix MatHeII;

//==================================================================================================
void compute_source_terms_atomic(const Cosmos &cosm, int nShells,
                                 const vector<double> &xarr,
                                 const vector<double> &Dnarr,
                                 double Tg, double Te,
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dt)
{
    if(!Atoms_are_initialized)
    {
        HIA.init(nShells, 1, 1.0, 0, 1, 0);
        HeIIA.init(nShells, 2, const_malpha_mp, 0, 1, 0);

        Set_l_changing_cols(); Set_n_changing_cols(); Set_i_changing_cols();
    }
    
    return;
}

//==================================================================================================
//==================================================================================================



