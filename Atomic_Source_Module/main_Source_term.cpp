//====================================================================================================================
//
// The code computes the conductances for a set of "resolved" levels of the hydrogen atom.
//
// Author: Jens Chluba
// Johns Hopkins University
// 
// Date: 28-July-2014
//====================================================================================================================
// 06.10.2015: the upper frequecny bin for the fb spectrum is now explicitly determined for every call. This made
//             the conductance precision independent of the lower redshift point and is more accurate for high-z

//====================================================================================================================
// Standards
//====================================================================================================================
#include <stdio.h>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

//====================================================================================================================
// Relevant external lib files
//====================================================================================================================
#include "Atom.h"
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Atomic_Source_term.h"

//====================================================================================================================
// cosmology object
//====================================================================================================================
#include "Cosmos.h"
#include "constants.Recfast.h"

double const_HI_A2s_1s = const_HI_A2s_1s_0;                         // initial setting of the values
double const_sigT      = const_sigT_0;
double const_HeI_A2s_1s = const_HeI_A2s_1s_0;

double RECFAST_atomic_constants::RF_Lam2s1sH = 8.22458; // Recfast++ default value (old value)

//====================================================================================================================
// some settings for codes
//====================================================================================================================
int output_precision=5;
int verbosity=0;
bool do_y=0;

using namespace std;

//====================================================================================================================
// these functions are model functions; later they will be replaced with spline function for the numerical results
//====================================================================================================================
double xc_func(double z)
{
    double x_dc_0 = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5);
    double x_dc = x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*4.55e-10*(1.0+z)), 0.5);
    double x_br = 1.23e-3*pow((1.0+z)/2.0e+6, -0.672);
    
    return pow(pow(x_dc, 2)+pow(x_br, 2), 0.5);
}

// standard mu(x) approximation from Sunyaev & Zeldovich, 1970
double mu_model_mu(double x, double Dr_r, double xc){ return 1.4*Dr_r*exp(-xc/x); }

// equivalent of chemical potential for y-distortion
double mu_model_y(double x, double Dr_r, double dum)
{ return -Dr_r/4.0*exp(-1.0/pow(x/0.01, 2))*x*( x*(1.0+exp(-x))/one_m_expmx(x) - 4.0); }
//{ return -Dr_r*x*( x*(1.0+exp(-x))/one_m_expmx(x) - 4.0); }

double (*mu_model)(double x, double Dr_r, double xc)=(!do_y ? mu_model_mu : mu_model_y);

//====================================================================================================================
double Dn_n_model(double x, double z)
{
    // assumption is that mu << 1
    double xc=xc_func(z);
    double Dr_r=1.0; // , xc=0.01;
    double mux=mu_model(x, Dr_r, xc);
    return -mux/one_m_expmx(x);
}

//====================================================================================================================
double glob_z;
double Dn_n_func(double x){ return Dn_n_model(x, glob_z); }

//====================================================================================================================
//
// output to file
//
//====================================================================================================================
void output_spectral_data(all_z_dep_vars &D, const vector<double> &xarr,
                          const vector<double> &dnx_dt_Hy,
                          const vector<double> &dnx_dt_He,
                          const vector<double> &dnx_ff_dt,
                          const vector<double> &dnx_dc_dt)
{
    string filename = "./outputs/spectral_data_";
    filename+=to_string(D.z)+(do_y ? "_y.dat" : "_mu.dat");
    
    cout << filename << " " << D.z << endl;
    
    ofstream ofile(filename.c_str());
    ofile.precision(output_precision);
    ofile << "# nu| E [eV] | dnnu_dt | dnnu_ff_dt | Dn/n at z =" << D.z << endl;
    
    for(int k=0; k<(int)xarr.size(); k++)
    {
        double nu = xarr[k]*D.Tg*const_kB/const_h;
        ofile << scientific << nu << " " << xarr[k]*D.Tg*const_kB/const_e << " ";
        // dn/dt where overall coefficient is NH Ne c sigT
        ofile << scientific << D.Np/D.NH*dnx_dt_Hy[k] + D.NHeIII/D.NH*dnx_dt_He[k] << " ";
        ofile << scientific << dnx_ff_dt[k] << " " << dnx_dc_dt[k] << " ";
        ofile << scientific << Dn_n_func(nu) << endl;
    }

    ofile.close();

    return;
}

//====================================================================================================================
//
// do intergral over DNnu/dnu
//
//====================================================================================================================
double compute_DNnu_integral(all_z_dep_vars &D, const vector<double> &xarr, const vector<double> &dnx_dt)
{
    double r=0.0, x0=0.0;
    
    int nx=dnx_dt.size();
    for(int i=0; i<nx; i++)
        if(xarr[i]>x0) r+=dnx_dt[i];
    
    return r;
}

//====================================================================================================================
//
// write departure coefficient
//
//====================================================================================================================
void write_bi(all_z_dep_vars &D, Gas_of_Atoms &HIAtom, const vector<double> &bi, ofstream &ofile)
{
    int neq=HIAtom.Get_total_number_of_Levels();
    ofile << D.z << " ";
    for(int i=0; i<neq; i++) ofile << bi[i] << " ";
    ofile << endl;
    return;
}

//====================================================================================================================
//
// main call of code
//
//====================================================================================================================
int main(int narg, char *args[])

{
    int nShells=20;
    int ZHe=2; double AHe=const_malpha_mp; //const_malpha_mp comes from physical_consts.h
    int ZHy=1; double AHy=1.0;
    cout.precision(10);

    //================================================================================================
    // Cosmology object
    //================================================================================================
    double h100=0.71, T0=2.725, Yp=0.24, Neff=3.046;
    double zstart=1.0e+7, zend=1.0;
    double Om0=0.26, Omb=0.044, OmL=0.0, Omk=0.0;
    double Omegas[7]={Om0+OmL+Omk, Om0*h100*h100, Omb*h100*h100, OmL, 1.14, 0, 1};
    
    Cosmos cosm(h100, T0, Yp, Omegas, zstart, zend, Neff);
    cosm.init_splines();

    //================================================================================================
    // Setting up the hydrogen atom need to be done ONCE only before creating the tables
    //================================================================================================
    Gas_of_Atoms HyAtom(nShells, ZHy, AHy, 0, 1, 0);
    Gas_of_Atoms HeAtom(nShells, ZHe, AHe, 0, 1, 0);
    // workspace for LA routine
    Sparse_Matrix MatHI;
    Sparse_Matrix MatHeII;

    //================================================================================================
    // switch on collisions
    //================================================================================================
    Set_l_changing_cols(); Set_n_changing_cols(); Set_i_changing_cols();
    
    //================================================================================================
    // external x-grid
    //================================================================================================
    int nx=5000, nz=100;
    all_z_dep_vars D;
    vector<double> xarr(nx), nu_true(nx), dnu(nx), zarr(nz);
    vector<double> dnx_dt_Hy(nx, 0.0), dnx_dt_He(nx, 0.0), dnx_ff_dt(nx, 0.0), dnx_dc_dt(nx, 0.0);
    vector<double> biHI, biHeII;
    
    init_xarr(1.0e-4, 150.0, &xarr[0], nx, 1, 0);
    init_xarr(3000.0, 1.0e+6, &zarr[0], nz, 1, 0);
    
    //================================================================================================
    // main computation of source term; return \int_bin dn_dt dnu in units of Ne NH c sigma_T
    //================================================================================================
    string name="./outputs/N_nu_dot_evolve_atomic";
    name+="_nS_"+int_to_string(nShells)+(do_y ? "_y.dat" : "_mu.dat");
    ofstream Nfile(name.c_str());
    Nfile.precision(output_precision);

    name="./outputs/bi_atomic_HI";
    name+="_nS_"+int_to_string(nShells)+(do_y ? "_y.dat" : "_mu.dat");
    ofstream bifileHI(name.c_str());
    bifileHI.precision(output_precision);

    name="./outputs/bi_atomic_HeII";
    name+="_nS_"+int_to_string(nShells)+(do_y ? "_y.dat" : "_mu.dat");
    ofstream bifileHeII(name.c_str());
    bifileHeII.precision(output_precision);

    bool fbb=0, ffb=1;
    for(int i=0; i<nz; i++)
    {
        D.z=zarr[i]; D.Tg=cosm.Te(D.z); D.Te=cosm.Te(D.z);
        D.NH=cosm.NH(D.z); D.Ne=cosm.Ne(D.z); D.Np=cosm.Np(D.z);
        D.NHeII=cosm.NHeII(D.z); D.NHeIII=cosm.NHeIII(D.z);
        glob_z=D.z;

        compute_source_terms_atomic(D, HyAtom, xarr, biHI, MatHI, fbb, ffb, Dn_n_func, dnx_dt_Hy);
        compute_source_terms_atomic(D, HeAtom, xarr, biHeII, MatHeII, fbb, ffb, Dn_n_func, dnx_dt_He);
        
        compute_source_term_ff(D, xarr, Dn_n_func, dnx_ff_dt);
        compute_source_term_dc(D, xarr, Dn_n_func, dnx_dc_dt);

        //============================================================================================
        // output to file
        //============================================================================================
        if(i%10==0) output_spectral_data(D, xarr, dnx_dt_Hy, dnx_dt_He, dnx_ff_dt, dnx_dc_dt);
        
        //============================================================================================
        // do intergral over DNnu/dnu
        //============================================================================================
        double DNdot_Hy=compute_DNnu_integral(D, xarr, dnx_dt_Hy);
        double DNdot_He=compute_DNnu_integral(D, xarr, dnx_dt_He);
        double DNdot_ff=compute_DNnu_integral(D, xarr, dnx_ff_dt);
        double DNdot_dc=compute_DNnu_integral(D, xarr, dnx_dc_dt);

        Nfile << scientific << D.z << " "
              << D.Np/D.NH*DNdot_Hy << " " << D.NHeIII/D.NH*DNdot_He << " "
              << D.Np/D.NH*DNdot_Hy + D.NHeIII/D.NH*DNdot_He << " "
              << DNdot_ff << " " << DNdot_dc << " ";
        Nfile << endl;
        
        //============================================================================================
        // output departure coefficients
        //============================================================================================
        write_bi(D, HyAtom, biHI, bifileHI);
        write_bi(D, HeAtom, biHeII, bifileHeII);

        if(verbosity>3) wait_f_r();
    }

    Nfile.close();
    bifileHI.close();
    bifileHeII.close();

    ofstream xcfile("./outputs/xc_evolve.dat");
    xcfile.precision(output_precision);
    xcfile << "# z | x_c" << endl;
    
    for(int k=0; k<nz; k++)
    {
        double xc_val = xc_func(zarr[k]);
        xcfile << scientific << zarr[k] << " " << xc_val << " ";
        xcfile << endl;
    }
    
    xcfile.close();

    return 0;
}

//====================================================================================================================
//====================================================================================================================
