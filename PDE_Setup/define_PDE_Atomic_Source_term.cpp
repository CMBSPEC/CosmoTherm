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
struct Interpolation_data
{
    vector<double> xea;
    vector<double> dn_n;
    vector<double> dn_dt_HI;
    vector<double> dn_dt_HeII;
    vector<double> biHI;
    vector<double> biHeII;
    
    double xemin, xemax;
    int nxe, istart;
    all_z_dep_vars D;
};

Interpolation_data It_Data;

double Dn_n_function(double xe)
{
    if(xe<It_Data.xemin || xe>It_Data.xemax) return 0.0;
    
    int npol=3;
    double y, dy;
    polint_JC(&It_Data.xea[0], &It_Data.dn_n[0], It_Data.nxe, xe, It_Data.istart, npol, &y, &dy);
    
    return y;
}

//====================================================================================================================
//
// output to file
//
//====================================================================================================================
void output_spectral_data_tests(Interpolation_data &ID)
{
    string filename = "./outputs/spectral_data.dat";
    
    ofstream ofile(filename.c_str());
    ofile.precision(6);
    ofile << "# nu| E [eV] | dnnu_dt | dnnu_ff_dt | Dn/n at z =" << ID.D.z << endl;
    
    vector<double> dn_dt_ff(ID.nxe, 0.0);
    vector<double> dn_dt_dc(ID.nxe, 0.0);
    
    // BR and DC contributions
    compute_source_term_ff(ID.D, ID.xea, Dn_n_function, dn_dt_ff);
    compute_source_term_dc(ID.D, ID.xea, Dn_n_function, dn_dt_dc);
    
    for(int k=0; k<(int)ID.xea.size(); k++)
    {
        double Dn_n=Dn_n_function(ID.xea[k]), x2=ID.xea[k]*ID.xea[k];
        
        ofile << scientific << ID.xea[k] << " ";
        // dn/dt where overall coefficient is Ne Nc c sigT
        ofile << scientific << x2*(ID.D.Np/ID.D.NH*ID.dn_dt_HI[k] + ID.D.NHeIII/ID.D.NH*ID.dn_dt_HeII[k]) << " ";
        ofile << scientific << x2*(dn_dt_ff[k] + dn_dt_dc[k]) << " " << Dn_n << endl;
    }
    
    ofile.close();
    
    //wait_f_r();
    
    return;
}

//==================================================================================================
void compute_source_terms_atomic(double z, Cosmos &cosm, int nShells,
                                 const vector<double> &xarr,
                                 const vector<double> &Dnarr,
                                 double Tg, double Te,
                                 bool do_bb, bool do_fb,
                                 vector<double> &dnx_dz)
{
    //==============================================================================================
    // Atomic species
    //==============================================================================================
    if(!Atoms_are_initialized)
    {
        HIA.init(nShells, 1, 1.0, 0, 1, 0);
        HeIIA.init(nShells, 2, const_malpha_mp, 0, 1, 0);

        It_Data.biHI.resize(HIA.Get_total_number_of_Levels());
        It_Data.biHeII.resize(HeIIA.Get_total_number_of_Levels());

        Set_l_changing_cols(); Set_n_changing_cols(); Set_i_changing_cols();
        unSet_do_Nnu();
        Atoms_are_initialized=1;
    }
    
    //==============================================================================================
    // set up interpolation functions
    //==============================================================================================
    if(It_Data.xea.size()==0)
    {
        It_Data.xea=xarr; It_Data.dn_n=xarr;
        It_Data.nxe=xarr.size();
        It_Data.dn_dt_HI.resize(It_Data.nxe); It_Data.dn_dt_HeII.resize(It_Data.nxe);
        It_Data.istart=0;
    }
    
    //----------------------------------------------------------------------------------------------
    // convert solution
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double x=xarr[k], xe=xarr[k]*Tg/Te;
        double Dnbb_nbb=-one_m_expmx(x-xe)/one_m_expmx(x), expmxe=exp(-xe);
        It_Data.xea[k]=xe;
        It_Data.dn_n[k]=(Dnarr[k]*one_m_expmx(xe)+Dnbb_nbb*expmxe)/expmxe; // == (Dn+npl-nple)/nple
    }
    
    It_Data.xemin=It_Data.xea[0];
    It_Data.xemax=It_Data.xea.back();

    //==============================================================================================
    // redshift dependent info
    //==============================================================================================
    It_Data.D.z=z; It_Data.D.Tg=Tg; It_Data.D.Te=Te;
    It_Data.D.NH=cosm.NH(z); It_Data.D.Ne=cosm.Ne(z); It_Data.D.Np=cosm.Np(z);
    It_Data.D.NHeII=cosm.NHeII(z); It_Data.D.NHeIII=cosm.NHeIII(z);
    
    //==============================================================================================
    // compute the source term
    //==============================================================================================
    // HI contribution
    compute_source_terms_atomic(It_Data.D, HIA, It_Data.xea, It_Data.biHI, MatHI,
                                do_bb, do_fb, Dn_n_function, It_Data.dn_dt_HI);
    // HeII contribution
    compute_source_terms_atomic(It_Data.D, HeIIA, It_Data.xea, It_Data.biHeII, MatHeII,
                                do_bb, do_fb, Dn_n_function, It_Data.dn_dt_HeII);
    
    //============================================================================================
    // output to file
    //============================================================================================
    output_spectral_data_tests(It_Data);
    
    //==============================================================================================
    // convert source term
    //==============================================================================================
    // routine returns everything in units Ne Nc c sigT
    // Also need dn_dt --> dn_dz giving --> -a/H with a=1/(1+z)
    // Then finally, because the code returns <dnx_dt>_bin one has a factor of 1/Dnu
    //----------------------------------------------------------------------------------------------
    double fac=-It_Data.D.Ne*const_cl*const_sigT/cosm.H(z)/(1.0+z);
    
    for(int k=0; k<It_Data.nxe-1; k++)
    {
        double Dnu=(It_Data.xea[k+1]-It_Data.xea[k])*Te/const_h_kb;
        dnx_dz[k]=fac*(It_Data.D.Np*It_Data.dn_dt_HI[k]+It_Data.D.NHeIII*It_Data.dn_dt_HeII[k])/Dnu;
    }
    dnx_dz.back()=0.0;
    
    return;
}

//==================================================================================================
//==================================================================================================



