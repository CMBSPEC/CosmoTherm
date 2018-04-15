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
bool Lyn_esc=1, Lyc_esc=1;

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
    compute_source_term_ff(ID.D, Dn_n_function, ID.xea, dn_dt_ff);
    compute_source_term_dc(ID.D, Dn_n_function, ID.xea, dn_dt_dc);
    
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
                                 vector<double> &dnx_dz,
                                 bool do_output)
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
        // conversion to Dn/npl for npl(Te)
        It_Data.dn_n[k]=(Dnarr[k]*one_m_expmx(xe)+Dnbb_nbb*expmxe)/expmxe; // == (Dn+npl-nple)/nple
    }
    
    It_Data.xemin=It_Data.xea[0];
    It_Data.xemax=It_Data.xea.back();

    //==============================================================================================
    // redshift dependent info
    //==============================================================================================
    // Tg == Te since B_nu(Te) is used as reference
    all_z_dep_vars P=It_Data.D;
    P.z=z; P.Tg=Te; P.TCMB=cosm.TCMB(z); P.Te=Te;
    P.NH=cosm.NH(z); P.Ne=cosm.Ne(z); P.Np=cosm.Np(z);
    P.NHeII=cosm.NHeII(z); P.NHeIII=cosm.NHeIII(z);
    P.Hz=cosm.H(z);

    //==============================================================================================
    // compute the source term
    //==============================================================================================
    for(int k=0; k<It_Data.nxe-1; k++) It_Data.dn_dt_HI[k]=It_Data.dn_dt_HeII[k]=0.0;

    // HI contribution
    P.N1s_eq=P.Ne*P.Np*fi_eq(1, 0, P.Te, HIA);
    P.N1s=(z<3350 ? cosm.N1s(z) : P.N1s_eq);
    compute_source_terms_atomic(Lyn_esc, Lyc_esc, P, HIA, It_Data.xea, It_Data.biHI,
                                MatHI, Dn_n_function, do_bb, do_fb, It_Data.dn_dt_HI);
    //compute_source_term_Lyc_eq(P, HIA, It_Data.xea, Dn_n_function, It_Data.dn_dt_HI);
    
    // HeII contribution
    P.N1s_eq=P.Ne*P.NHeIII*fi_eq(1, 0, P.Te, HeIIA);
    P.N1s=P.N1s_eq; // no real HeII sol used at this point
    compute_source_terms_atomic(Lyn_esc, Lyc_esc, P, HeIIA, It_Data.xea, It_Data.biHeII,
                                MatHeII, Dn_n_function, do_bb, do_fb, It_Data.dn_dt_HeII);
    //compute_source_term_Lyc_eq(P, HeIIA, It_Data.xea, Dn_n_function, It_Data.dn_dt_HeII);

    //============================================================================================
    // output to file
    //============================================================================================
    if(do_output) output_spectral_data_tests(It_Data);
    
    //==============================================================================================
    // convert source term
    //==============================================================================================
    // routine returns everything in units Ne Nc c sigT
    // Also need dn_dt --> dn_dz giving --> -a/H with a=1/(1+z)
    // Then finally, because the code returns <dnx_dt>_bin one has a factor of 1/Dnu
    //----------------------------------------------------------------------------------------------
    double fac=-P.Ne*const_cl*const_sigT/cosm.H(z)/(1.0+z);
    
    for(int k=0; k<It_Data.nxe-1; k++)
    {
        double Dnu=(It_Data.xea[k+1]-It_Data.xea[k])*Te/const_h_kb;
        dnx_dz[k]=fac*(P.Np*It_Data.dn_dt_HI[k]+P.NHeIII*It_Data.dn_dt_HeII[k])/Dnu;
    }
    dnx_dz.back()=0.0;
    
    return;
}

//====================================================================================================================
//
// output cross section to file
//
//====================================================================================================================
void output_cross_section_data_tests(double z, const vector<double> &xarr, vector<double> &sigma)
{
    string filename = "./outputs/cross_section_data.dat";
    
    ofstream ofile(filename.c_str());
    ofile.precision(6);
    ofile << "# nu| E [eV] | <sigma_at> at z =" << z << endl;
    
    for(int k=0; k<(int)xarr.size(); k++)
    {
        ofile << scientific << xarr[k] << " ";
        // sigma/sigT = (Np/NH sig_HI + NHeII/NH sig_HeII)/sigT
        ofile << scientific << sigma[k] << " ";
        ofile << endl;
    }
    
    ofile.close();
    
    //wait_f_r();
    
    return;
}

//==================================================================================================
void compute_sigma_atomic(double z, Cosmos &cosm, int nShells,
                          const vector<double> &xarr,
                          double Tg, double Te,
                          bool do_bb, bool do_fb,
                          vector<double> &sigma,
                          bool do_output)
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

    //==============================================================================================
    // redshift dependent info
    //==============================================================================================
    It_Data.D.NH=cosm.NH(z); It_Data.D.Ne=cosm.Ne(z); It_Data.D.Np=cosm.Np(z);
    It_Data.D.NHeII=cosm.NHeII(z); It_Data.D.NHeIII=cosm.NHeIII(z);
    
    //==============================================================================================
    // compute the source term
    //==============================================================================================
    for(int k=0; k<(int)xarr.size()-1; k++) It_Data.dn_dt_HI[k]=It_Data.dn_dt_HeII[k]=0.0;
    
    // HI contribution
    compute_cross_sections_atomic(Tg, Te, HIA, xarr, do_bb, do_fb, It_Data.dn_dt_HI);
    // HeII contribution
    compute_cross_sections_atomic(Tg, Te, HeIIA, xarr, do_bb, do_fb, It_Data.dn_dt_HeII);
    
    //==============================================================================================
    // convert source term
    //==============================================================================================
    // routine returns everything in units <sigma>_bin/sigT, so one has a factor of 1/Dnu
    //----------------------------------------------------------------------------------------------
    for(int k=0; k<(int)xarr.size()-1; k++)
    {
        double Dnu=(xarr[k+1]-xarr[k])*Tg/const_h_kb;
        sigma[k]=(It_Data.D.Np*It_Data.dn_dt_HI[k]+It_Data.D.NHeIII*It_Data.dn_dt_HeII[k]);
        sigma[k]/=It_Data.D.NH * Dnu;
        
        cout << HIA.Level(0).sig_phot_ion_nuc()/const_sigT/Dnu << endl;
        
        sigma[k]=HIA.Level(0).sig_phot_ion_nuc()/const_sigT/Dnu;
    }
    sigma.back()=0.0;
    
    //============================================================================================
    // output to file
    //============================================================================================
    if(do_output) output_cross_section_data_tests(z, xarr, sigma);
    
    return;
}

//==================================================================================================
void compute_sigmaLyc_atomic(double z, Cosmos &cosm, int nShells,
                             const vector<double> &xarr,
                             double Tg, double Te,
                             vector<double> &sigma,
                             bool do_output)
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
    
    //==============================================================================================
    // redshift dependent info
    //==============================================================================================
    It_Data.D.NH=cosm.NH(z); It_Data.D.Ne=cosm.Ne(z); It_Data.D.Np=cosm.Np(z);
    It_Data.D.NHeII=cosm.NHeII(z); It_Data.D.NHeIII=cosm.NHeIII(z);
    
    //==============================================================================================
    // compute the source term
    //==============================================================================================
    for(int k=0; k<(int)xarr.size()-1; k++) It_Data.dn_dt_HI[k]=It_Data.dn_dt_HeII[k]=0.0;
    
    //==============================================================================================
    // return Ly-c cross section for given NHI1s and NHeIII1s
    //==============================================================================================
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double nu=xarr[k]*Tg/const_h_kb;
        double XHI1s=cosm.X1s(z);
        sigma[k]=HIA.Level(0).sig_phot_ion(nu)*exp(-xarr[k]*Tg/Te)*XHI1s/(const_sigT*It_Data.D.Ne);
        // helium II
        //sigma[k]+=HIA.Level(0).sig_phot_ion(nu)*XHI1s/(const_sigT*It_Data.D.Ne);
    }
    
    //============================================================================================
    // output to file
    //============================================================================================
    if(do_output) output_cross_section_data_tests(z, xarr, sigma);
    
    return;
}

//==================================================================================================
double compute_T_atomic(double z,
                        const vector<double> &xarr,
                        const vector<double> &yarr,
                        const vector<double> Int_li,
                        double phi, int nShells,
                        const vars_PDE_def &DEF)
{
    double r=0.0;

    vector<double> sigma(xarr.size());
    //compute_sigma_atomic(z, *(V.cosm), nShells, xi, DEF.Tg, DEF.Te, do_bb, do_fb, sigma, 1);
    compute_sigmaLyc_atomic(z, *(DEF.cosm), nShells, xarr, DEF.Tg, DEF.Te, sigma, 1);

    for(int k=5; k<(int)xarr.size()-5; k++)
    {
        double x=xarr[k];
        
        double dF=one_m_expmx((1.0-phi)*x)/ DEF.one_m_exp_mx[k];
        dF+=one_m_expmx(-phi*x)*yarr[k];
        
        double K_x=sigma[k]*DEF.NH*pow(x, 3);
        
        r+=K_x*dF*Int_li[k];
    }
    
    return r;
}

//==================================================================================================
double compute_T_atomic_drho(double z,
                             const vector<double> &xarr,
                             const vector<double> &yarr,
                             const vector<double> Int_li,
                             int nShells,
                             const vars_PDE_def &DEF)
{
    double drho=DEF.Te/DEF.Tg*1.0e-8;
    double phi=DEF.Tg/(DEF.Te+drho*DEF.Tg);
    double dHatomic_drho=compute_T_atomic(z, xarr, yarr, Int_li, phi, nShells, DEF);
    
    phi=DEF.Tg/(DEF.Te-drho*DEF.Tg);
    dHatomic_drho-=compute_T_atomic(z, xarr, yarr, Int_li, phi, nShells, DEF);
    dHatomic_drho/=2.0*drho;
    
    return dHatomic_drho;
}

//==================================================================================================
//==================================================================================================



