//==================================================================================================
//
// Solve the thermalization problem for given initial spectrum
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Oct  2013
//
//==================================================================================================
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: added possibility to reset reference temperature
// 14.10.2013: changed step-size setting and update function for temperature shift

//==================================================================================================
// Standards
//==================================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>
#include <sstream>

//==================================================================================================
// required libs
//==================================================================================================
#include "routines.h"
#include "Cosmos.h"
#include "ODE_solver_Rec.h"
#include "PDE_solver.h"
#include "define_PDE.h"
#include "analytic_solutions.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;
using namespace ODE_solver_Rec;

//==================================================================================================
//
// flags for message output
//
//==================================================================================================
int show_messages=0;

//==================================================================================================
// different modules for this part of the code
//==================================================================================================
#include "./Setup_grid.cpp"

//==================================================================================================
// for xmgrace output
//==================================================================================================
#ifdef GRACE_DEFINED
#include "./Solve_PDE_Grace.cpp"
#endif

//==================================================================================================
//
// structure to communicate solution
//
//==================================================================================================
struct Solution_PDE_Data
{
    int npts;
    vector<double> xarr, yarr, yarr_in, Dyarr;
};

//==================================================================================================
//
// these pointers are set in the main solver call and are used by
// void fcn_jac_PDE and void fcn_jac_PDE_CKS
//
//==================================================================================================
Solution_PDE_Data *SPDE_ptr=NULL;
PDE_Stepper_Data *PDE_ptr=NULL;

//==================================================================================================
void init_PDE_memory_and_grid(Solution_PDE_Data &Sol, double xmin, double xmax, int npts)
{    
    //==============================================================
    // prepare grid
    //==============================================================
    //        init_PDE_xarr_log(Sol.xarr, xmin, xmax, npts);
    //        init_PDE_xarr_log_linear_dens(Sol.xarr, xmin, xmax, npts);
    //        init_PDE_xarr_log_linear(Sol.xarr, xmin, xmax, npts);
    init_PDE_xarr_log_linear_linear(Sol.xarr, xmin, xmax, npts);
    
    //==============================================================
    // allocate memory
    //==============================================================
    Sol.npts=(int)Sol.xarr.size();
    Sol.yarr.resize(npts, 1.0e-300);
    Sol.yarr_in.resize(npts, 1.0e-300);
    Sol.Dyarr.resize(npts, 1.0e-300);
    
    return;
}

//==================================================================================================
//
// functions to setup PDE-Solver
//
//==================================================================================================
void init_PDE_Solver(vector<double> &xarr, int nODE,
                     PDE_Stepper_Data &PDE_D,
                     ODE_solver_Solution &Sz,
                     ODE_solver_accuracies &tols)
{
    init_PDE_Stepper_Data(PDE_D, xarr.size());
    setup_Lagrange_interpolation_coefficients_O2_CODE(PDE_D, xarr, 1);  
    reset_PDE_solver_variables();
    
    int np=xarr.size()+nODE;
    Sz.y.resize(np, 0.0);
    Sz.dy.resize(np, 0.0);
    //
    tols.rel.resize(np, 0.0);
    tols.abs.resize(np, 0.0);
    
    //for(int i=0; i<np-1; i++) tols.abs[i]=1.0e-16/(exp(xarr[i])-1.0);
    //tols.abs[0]=tols.abs[np-2]=1.0e-10;
    tols.rel[np-1]=1.0e-4;
    tols.abs[np-1]=1.0e-20;

    for(int i=10; i<np-10; i++)
    {
        if(xarr[i]>0.1 && xarr[i]<15.0)
        {
            tols.rel[i]=1.0e-4;
            tols.abs[i]=1.0e-20/(exp(xarr[i])-1.0);
        }

        if(xarr[i]>1.0e-4 && xarr[i]<1.0e-3)
        {
            tols.rel[i]=1.0e-3;
            tols.abs[i]=1.0e-20/(exp(xarr[i])-1.0);
        }

 /*       if(xarr[i]>80.0 && xarr[i]<100.0)
        {
            tols.rel[i]=1.0e-3;
            tols.abs[i]=1.0e-20/(exp(xarr[i])-1.0);
        }
*/    }
    
    return;
}

//==================================================================================================
//
// load energy injection history given by dQ/dz/rho_g; The file is assume to have two columns (z, X)
//
//==================================================================================================
int load_energy_injection_history(string filename)
{
    ifstream ifile;
    ifile.open(filename.c_str());
    double dum;
    vector<double> z, X;
    
    while(ifile)
    {
        ifile >> dum;
        z.push_back(dum);
        ifile >> dum;
        X.push_back(dum);
    }
    
    ifile.close();
    
    int nxi=z.size()-2;
    cout << " Loaded dQ/dz at " << nxi << " points\n" << endl;
    
    return calc_spline_coeffies_JC(nxi, &z[0], &X[0], "dQ/dz/rho_g");
}

//==================================================================================================
//
// Solve simple coupled equation for total energetics of problem
//
//==================================================================================================
double Solve_global_energetics(double zs, double ze, Cosmos &cosm, string path, string endname)
{
    cout << " Computing solution for total energetics of the Universe. " << endl; 
    
    ODE_solver_Solution Sz_e; 
    ODE_solver_accuracies tols_e; 
    ODE_Solver_data ODE_Solver_info_PDE_e;
    
    Sz_e.y .resize(3);
    Sz_e.dy.resize(3);
    
    tols_e.rel.resize(3, 1.0e-5);
    tols_e.abs.resize(3, 1.0e-80);
    
    Sz_e.z=zs;
    Sz_e.y[0]=0.0;
    Sz_e.y[1]=0.0;
    Sz_e.y[2]=0.0;
    
    ODE_Solver_info_PDE_e.Snewptr=NULL;
    ODE_Solver_set_up_solution_and_memory(Sz_e, tols_e, ODE_Solver_info_PDE_e, fcn_jac_energy, 0);

    string fname=path+"./temp/energies"+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    double dz_z=1.0e-2;
    double zin=zs, zout, dz;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        
        //================================================================================
        // do time-step
        //================================================================================
        ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, 5.0e-5*zin, Sz_e, ODE_Solver_info_PDE_e);
        
//        cout << zout << " " << Sz_e.y[0] << " " << Sz_e.y[1] << " " << Sz_e.y[2] << endl;
        
        ofile << zout 
              << " " << fabs(Sz_e.y[0])
              << " " << const_me_gr*fabs(Sz_e.y[0])*pow(1.0+zout, 3) 
              << " " << Sz_e.y[1] << " " << fabs(Sz_e.y[1])
              << " " << const_me_gr*Sz_e.y[1]*pow(1.0+zout, 4) 
              << " " << const_me_gr*fabs(Sz_e.y[1])*pow(1.0+zout, 4)
              << " " << Sz_e.y[2] << " " << fabs(Sz_e.y[2]) 
              << " " << compute_Drho_rho(zout, zs)*cosm.rho_g_1_cm3(0.0) << endl;
        
        zin=zout;
    }
    while(zout>ze);

    ofile.close();
    clear_SolverData(ODE_Solver_info_PDE_e);
    
    cout << "\n Done. " << endl << endl; 
        
    return Sz_e.y[1]*pow(1.0+zout, 4)/cosm.rho_g_1_cm3(zout); // Drho_rho
}

//==================================================================================================
//
// to output solution for spectrum
//
//==================================================================================================
void output_solution(ofstream &ofile, double zout, double Tg, double Te,
                     vector<double> &xarr, vector<double> &yarr)
{
    vector<double> K=def_PDE_thermalization_Get_Kx();
    
    ofile << "# spectral distortion at z= " << scientific << zout << endl;
    ofile << "# columns are: x, x^3*Dn_x, x^3*n_x, Dn_x/nPl_x, (T-TCMB)/TCMB, ";
    ofile << " DI [1e-26 W m^-2 s^-1 Hz^-1 sr^-1], DI_CMB [1e-26 W m^-2 s^-1 Hz^-1 sr^-1],";
    ofile << " mug, mue, K_x\n#" << endl;
    
    for(int i=0; i<(int)xarr.size(); i++)
    {
        double x=xarr[i], exp_x=exp(-x);
        double npl_x=exp_x/(1.0-exp_x);
        double G_x=x*npl_x/(1.0-exp_x);
        double DT_T=def_PDE_thermalization_Get_Tg_fac()-1.0;

        ofile << x
              << " " << yarr[i]*pow(x, 3) << " " << (yarr[i]+npl_x)*pow(x, 3)
              << " " << yarr[i]/npl_x     
              << " " << compute_Tg_x(x, yarr[i], def_PDE_thermalization_Get_Tg_fac())-1.0 
              << " " << 2.699e+8*yarr[i]*pow(x, 3)  
              << " " << 2.699e+8*(yarr[i]+G_x*DT_T)*pow(x, 3)  
              << " " << compute_mu(x, yarr[i], Tg, Tg)
              << " " << compute_mu(x, yarr[i], Tg, Te)
              << " " << K[i] << endl;
    }           
    
    ofile.close();  
    
    return;
}

//==================================================================================================
void output_solution(int output_count, string path, string endname, 
                     double zout, double Tg, double Te,
                     vector<double> &xarr, vector<double> &yarr)
{
    string fname=path+"./temp/Sol/sol."+int_to_string(output_count, 6)+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    
    output_solution(ofile, zout, Tg, Te, xarr, yarr);
    
    //wait_f_r();
    
    return;
}

//==================================================================================================
void output_solution_with_analytics(int output_count, string path, string endname,
                                    double zout, double Tg, double Te,
                                    vector<double> &xarr, vector<double> &yarr, Cosmos &cosm)
{
    //if(zout>5.0e+5) return;
    
    //zout = 5.9992078782410836e+06;
    //zout = 4.8081056113527121e+05;
    
    string fname=path+"./temp/Sol/Sol_ana.w_match.DK"+int_to_string(output_count, 6)+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    
    ofile << "# spectral distortion at z= " << scientific << zout << endl;
    ofile << "# columns are: x, mu_num, mu_num_Te, mu_0, mu_1, ";
    ofile << "\n#" << endl;
    
    double xc=compute_xc(Tg,
                         def_PDE_thermalization_Get_Np(),
                         def_PDE_thermalization_Get_NHeII(),
                         def_PDE_thermalization_Get_NHeIII());

    cout << kappa_integral_O1(zout, cosm) << " " << xc << " " << zout << endl;
    cout << kappa_integral_O1_log_only(zout, cosm) << " " << xc << " " << zout << endl;
    
    double DN_N=def_PDE_thermalization_Get_DG21_G21();
    double DE_E=def_PDE_thermalization_Get_DG31_G31();
    double DelTeffN=def_PDE_thermalization_Get_DTg_eff_Num()/def_PDE_thermalization_Get_Tg();

    double mu_norm=(3.0*DE_E-4.0*DN_N)/2.1419;
    
    cout << mu_norm << endl;
    
    //wait_f_r();
    
    for(int i=0; i<(int)xarr.size(); i++)
    {
        double x=xarr[i];
        ofile << x
        << " " << compute_mu(x, yarr[i], Tg, Tg)
        << " " << compute_mu(x, yarr[i], Tg, Te)
        << " " << compute_mu(x, yarr[i]+temperature_shift(x, DelTeffN), Tg*(1.0+DelTeffN), Te)/mu_norm
        << " " << mu_sol_O0(1.0, x, zout, cosm)
        << " " << mu_sol_O1_log_only(1.0, x, zout, cosm)
        << " " << mu_sol_O1(1.0, x, zout, cosm)
        << " " << mu_sol_Khatri(1.0, x, zout, cosm)
        << " " <<  D_em_func(x, xc, Tg,
                             def_PDE_thermalization_Get_Np(),
                             def_PDE_thermalization_Get_NHeII(),
                             def_PDE_thermalization_Get_NHeIII())
        << " " <<  D_em_func(x, compute_xc(Tg,
                                           def_PDE_thermalization_Get_Np(),
                                           def_PDE_thermalization_Get_NHeII(),
                                           def_PDE_thermalization_Get_NHeIII(), 0.5), Tg,
                             def_PDE_thermalization_Get_Np(),
                             def_PDE_thermalization_Get_NHeII(),
                             def_PDE_thermalization_Get_NHeIII())
        << endl;
    }
    
    ofile.close();
    
    wait_f_r();
    
    return;
}

//==================================================================================================
void output_Greens(string path, string endname,
                   double zs, double zh, double ze,
                   double Tg, double Te, double Tz,
                   double Tgin, double Tglast, double Teff, double TeffN,
                   double J_bb,
                   vector<double> &xarr, vector<double> &yarr)
{
    string fname=path+"./Dn_0"+endname;
    ofstream ofile(fname.c_str());
    ofile.precision(16);

    ofile << "# spectral distortion at z= " << scientific << ze << endl;
    ofile << "# columns are: x, nu [GHz], x^3*Dn_x, (T-TCMB)/TCMB, ";
    ofile << " DI [1e-26 W m^-2 s^-1 Hz^-1 sr^-1], mug\n#" << endl;
    
    double T0=Tz/(1.0+ze);

    ofile << "# below zh || ze || Drho/rho || Te || Tg || Tz || Tgin || Tglast || Teff || TeffN || T0 || J_bb" << endl;
    ofile << "# " << zh << " " << ze << " " << compute_Drho_rho(ze, zs)
          << " " << Te << " " << Tg << " " << Tz
          << " " << Tgin << " " << Tglast << " " << Teff << " " << TeffN << " " << T0 << " " << J_bb << "\n#" << endl;
    
    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/T0, 3)*1.0e+26/1.0e+3; // ~ 2.701e+8
    
    for(int i=0; i<(int)xarr.size(); i++)
    {
        double x=xarr[i], nuGHz=x/(const_h_kb/T0)/1.0e+9;
        
        if(!(x<1.0e-3 || x>40.0))
            ofile << scientific << x << " "
                  << nuGHz << " " << yarr[i]*pow(x, 3) << " "
                  << compute_Tg_x(x, yarr[i], def_PDE_thermalization_Get_Tg_fac())-1.0 << " "
                  << fac*yarr[i]*pow(x, 3) << " "
                  << compute_mu(x, yarr[i], Tg, Tg) << " "
                  << endl;
    }
 
    ofile.close();
    
    return;
}

//==================================================================================================
//
// some redshift dependent functions of interest
//
//==================================================================================================
void output_fz_functions(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=1000;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);
    
    cout << "\n Computing some redshift dependent functions. " << endl; 
    
    for(int k=0; k<np; k++)
    {
        double NH=cosm.NH(zarr[k]);
        double Te_Rec=cosm.Te(zarr[k]), Tz=cosm.TCMB(zarr[k]);
        double DH_H=compute_DHz_Hz(0.0, zarr[k]);
        double Dr_r=compute_Drho_rho(0.0, zarr[k]);
        double Teff=Tz*pow(1.0-Dr_r, 0.25);
        
        file << zarr[k] 
             << " " << cosm.H(zarr[k]) << " " << DH_H << " " << fabs(DH_H) 
             << " " << cosm.rho_g_g_cm3(zarr[k]) << " " << Dr_r << " " << fabs(Dr_r)
             << " " << Tz << " " << Teff/Tz-1.0 << " " << fabs(Teff/Tz-1.0)
             << " " << Te_Rec/Tz-1.0 << " " << fabs(Te_Rec/Tz-1.0) 
             << " " << cosm.N1s(zarr[k])/NH << " " << cosm.NHeI(zarr[k])/NH
             << endl;
    }
    
    zarr.clear();
    
    cout << " Done. " << endl << endl; 
    
    return;
}

//==================================================================================================
//
// xcritical frequencies
//
//==================================================================================================
void output_xc_functions(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=100;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);
    
    cout << "\n Computing some redshift dependent functions. " << endl;
    
    for(int k=0; k<np; k++)
    {
        double xc=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]));
        double xcstar=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]), 0.5);
        double xc_dc=8.599e-3*sqrt(zarr[k]/2.0e+6);
        //double xc_br=1.182e-3*pow(zarr[k]/2.0e+6, -0.692);
        double xc_br=1.231e-3*pow(zarr[k]/2.0e+6, -0.672);
        double xc_dc_rel=8.599e-3*sqrt(zarr[k]/2.0e+6)/sqrt(1.0+14.16*const_kb_mec2*cosm.TCMB(zarr[k])-xc_dc/2.0);
        double xctot=sqrt(xc_dc_rel*xc_dc_rel+xc_br*xc_br);
        
        file << zarr[k]
             << " " << xc << " " << xcstar << " " << xc_dc << " " << xc_br << " " << xc_dc_rel << " " << xctot
             << " " << fabs(compute_dlnxc_nr_dy(zarr[k], cosm))/xc/2.0
             << " " << fabs(compute_dlnxc_dy(zarr[k], cosm))/xc/2.0
             << " " << fabs(compute_dlnxc_dy(zarr[k], cosm))/2.0
             << " " << -0.7769*xc << " " << compute_dlnxc_dy(zarr[k], cosm)/2.0
             << endl;
        
        cout << zarr[k] << endl;
    }
    
    zarr.clear();
    
    cout << " Done. " << endl << endl;
    
    return;
}

//==================================================================================================
//
// emission integral
//
//==================================================================================================
void output_Imu_integral(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=50;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);
    
    cout << "\n Computing some redshift dependent functions. " << endl;
    
    for(int k=0; k<np; k++)
    {
        double z=zarr[k];
        
        double DImu_O0_no=DImu_integral_O0_no_norm(z, cosm);
        double DImu_O0=DImu_integral_O0(z, cosm);
        double DImu_O1=DImu_integral_O1(z, cosm);
        double DImu_O1_log_only=DImu_integral_O1_log_only(z, cosm);

        file << z
             << " " << DImu_O0_no*100.0 << " " << DImu_O0*100.0
             << " " << DImu_O1_log_only*100.0 << " " << DImu_O1*100.0
             << endl;
    }
    
    zarr.clear();
    
    cout << " Done. " << endl << endl;
    
    return;
}

//==================================================================================================
//
// visibility function
//
//==================================================================================================
void output_tau_mu_functions(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=100;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);
    
    cout << "\n Computing some redshift dependent functions. " << endl;
    
    double zmudc=Get_zmu_DC(cosm);
    
    for(int k=0; k<np; k++)
    {
        double xc=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]));
        double tauDC=pow(zarr[k]/zmudc, 2.5);
        double tauDC_num=tau_mu_Int_DC(zarr[k], cosm, 1.0);
        
        double DtauDC=Dtau_mu_Int_DC(zarr[k], cosm, 1.0);
        double tau_O0=tau_mu_Int_O0(zarr[k], cosm, 1.0);
        double tau_O1_log_only=tau_mu_Int_O1_log_only(zarr[k], cosm, 1.0);
        double tau_O1=tau_mu_Int_O1(zarr[k], cosm, 1.0);
        double tau_Khatri=tau_mu_Int_Khatri(zarr[k], cosm, 1.0);

        file << zarr[k] << " " << xc
        //<< " " << Int_Energy_mu0(xc) << " " << -1.1106 + 0.494*xc
        //<< " " << Int_Energy_mu1_log(xc) << " " << -(1.212 - 1.111*log(xc))
        //<< " " << Int_Energy_mu1_Dmu(xc) << " " << -(1.212 - 1.111*log(xc))
        //<< " " << Int_Energy_mu1_Dem(zarr[k], cosm)/3.0 << " " << -(1.212 - 1.111*log(xc))
        //
        << " " << tauDC << " " << tauDC_num
        << " " << DtauDC
        << " " << tau_O0
        << " " << tau_O1_log_only
        << " " << tau_O1
        << " " << tau_Khatri
        //
        << " " << (exp(-DtauDC)-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_O0))-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_O1_log_only))-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_O1))-1.0)*100.0
        << " " << (exp(-(DtauDC+tau_Khatri))-1.0)*100.0
        //
        << " " << exp(-tauDC)
        << " " << exp(-DtauDC-tauDC)
        << " " << exp(-(DtauDC+tau_O0+tauDC))
        << " " << exp(-(DtauDC+tau_O1_log_only+tauDC))
        << " " << exp(-(DtauDC+tau_O1+tauDC))
        << " " << exp(-(DtauDC+tau_Khatri+tauDC))
        << endl;
    }
    
    zarr.clear();
    
    cout << " Done. " << endl << endl;
    
    return;
}

//==================================================================================================
void output_Normalization_constant(ofstream &file, double zs, double ze, Cosmos &cosm)
{
    int np=500;
    vector<double> zarr(np);
    init_xarr(ze, zs, &zarr[0], np, 1, 0);
    
    cout << "\n Computing some redshift dependent functions. " << endl;
    
    for(int k=0; k<np; k++)
    {
        double xc=compute_xc(cosm.TCMB(zarr[k]), cosm.Np(zarr[k]), cosm.NHeII(zarr[k]), cosm.NHeIII(zarr[k]));
        double z=zarr[k];
        
        file << z << " " << xc
             << " " << A_standard(z, cosm) << " " << A_standard_approx(z, cosm)
             << " " << A_standard_plus_log(z, cosm) << " " << A_standard_plus_log_approx(z, cosm)
             << " " << A_all(z, cosm) << " " << A_all_approx(z, cosm)
             << endl;
    }
    
    zarr.clear();
    
    cout << " Done. " << endl << endl;
    
    return;
}

//==================================================================================================
//
// to compute solution for spectrum
//
//==================================================================================================
void fcn_jac_PDE(int *neq, double *z, double *y, double *f, int col)
{
    for(int k=0; k<*neq-1; k++) SPDE_ptr->yarr[k]=y[k];
    
    PDE_CODE_def(*neq, *z, SPDE_ptr->xarr, SPDE_ptr->yarr, y[*neq-1], *PDE_ptr, f, col);
    
    return;
}


//==================================================================================================
//
// shift spectrum from one reference temperature to the other
//
//==================================================================================================
void reset_CMB_temperature(const vector<double> &xa,
                           ODE_solver_Solution &Sz,
                           ODE_solver_accuracies &tols,
                           ODE_Solver_data &ODE_Solver_info_PDE,
                           bool show_mess=0)
{
    //==============================================================================================
    // shift reference spectrum from Tg-->Te
    //==============================================================================================
    reinitialze_PDE_def_vars(xa, Sz.y, Sz.z, show_mess);
    
    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    Sz.y[Sz.y.size()-1]=def_PDE_thermalization_Get_Drhoe();
    
    ODE_Solver_info_PDE.Snewptr=NULL;
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE, 0);

    return;
}

//==================================================================================================
//
// call solver to get solutions at different redshifts
//
// Te_mode==0: no extra heating;   mode==1: DM annihilation; 
//    mode==2: decaying particles; mode==3: quasi-instantaneous injection
//    mode==4: damping of acoustic waves; mode==5: tabulated energy injection history
//    mode==6: const mu=1.4 Drho/rho at zi
//    mode==7: delta-function energy release to determine Greens-function
//
//==================================================================================================
void Solve_Thermalization_Problem(double xmin, double xmax, 
                                  double zs, double ze, 
                                  int Te_mode, double f_ann, double z_h,
                                  int npts, Cosmos &cosm,
                                  string &path, string &addname, vector<double> &results)
{
    //==============================================================================================
    // general variables
    //==============================================================================================
    int em_mode=0; // mode< 0: emission off; mode==0: DC+BR; mode==1: DC; mode==2: BR;    
    
    //==============================================================================================
    int output_count=0;
    double dz_z=3.0e-3, Drho_rho=1.0e+300;
    
    bool solve_g_eng=1;
    bool output_rho =0;
    bool output_spec=1;
    int output_step_spec=1;

    //==============================================================================================
	// output for Grace
    //==============================================================================================
#ifdef GRACE_DEFINED
	bool out_put_GRACE=1;
    bool write_to_disk_GRACE=0;
	int GR_output_step=1;
#endif
    
    //==============================================================================================
    // extension for filename
    //==============================================================================================
    string exten="";
    
    if(Te_mode==0) exten=".cooling";
    else if(Te_mode==1) exten+=".annihilation";
    else if(Te_mode==2) exten+=".decay";
    else if(Te_mode==3) exten+=".delta";
    else if(Te_mode==4) exten+=".acoustic";
    else if(Te_mode==5) exten+=".loaded";
    else if(Te_mode==6) exten+=".const_mu";
    else if(Te_mode==7){ exten+=".Greens"; }
    else
    { 
        cout << " Solve_Thermalization_Problem :: this runmode does not exist. Exiting." << endl; 
        exit(0);
    } 
    
    exten+=".PDE_ODE";
    exten+=addname;
    string temp_path="";
    
    //==============================================================================================
    // Setup memory and initial grid, as well as the PDE solver
    //==============================================================================================
    Solution_PDE_Data SPDE_D;
    PDE_Stepper_Data PDE_D;
    
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info_PDE;
    
    init_PDE_memory_and_grid(SPDE_D, xmin, xmax, npts);
    init_PDE_Solver(SPDE_D.xarr, 1, PDE_D, Sz, tols);
    
    SPDE_ptr=&SPDE_D;
    PDE_ptr=&PDE_D;
    
    //==============================================================================================
	// load dQ/dz/rho from file
    //==============================================================================================
    int mem=0; 
    if(Te_mode==5) mem=load_energy_injection_history("./dQdz.dat");
    
    if(Te_mode==6) solve_g_eng=0;
    
    //==============================================================================================
    // Solve for total energetics
    //==============================================================================================
    if(solve_g_eng)
    {
        initialze_PDE_def_vars(em_mode, SPDE_D.xarr, SPDE_D.yarr, cosm, 
                               zs, ze, Te_mode, f_ann, z_h, Drho_rho, mem, 0, 0);
        
        Drho_rho=Solve_global_energetics(zs, ze, cosm, exten, temp_path);
    }
    
    //==============================================================================================
    // Setup initial variables for PDE setup routine; here also the initial spectrum is computed
    //==============================================================================================
    initialze_PDE_def_vars(em_mode, SPDE_D.xarr, SPDE_D.yarr, cosm, 
                           zs, ze, Te_mode, f_ann, z_h, Drho_rho, mem, 0, 1);
    
    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    Sz.z=zs;
    for(int i=0; i<(int)SPDE_D.yarr.size(); i++) Sz.y[i]=SPDE_D.yarr[i];
    Sz.y[Sz.y.size()-1]=def_PDE_thermalization_Get_Drhoe();
    
    ODE_Solver_info_PDE.Snewptr=NULL;
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE, 0);
    
    //==============================================================================================
	// prepare grace output
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(out_put_GRACE) prepare_Grace(write_to_disk_GRACE);	
#endif
    
    //==============================================================================================
    // outputs/names/etc
    //==============================================================================================
    string fname;
    ofstream rho_file, rho_z_file, f_z_file;

    if(output_rho)
    {
        fname=path+"rho_Tg_eff"+exten;
        rho_file.open(fname.c_str());
        rho_file.precision(16);

        fname=path+"rho_TCMB"+exten;
        rho_z_file.open(fname.c_str());
        rho_z_file.precision(16);

        fname=path+"fz"+exten;
        f_z_file.open(fname.c_str());
        f_z_file.precision(16);
        
        output_fz_functions(f_z_file, zs, ze, cosm);
        f_z_file.close();
    }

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
    
    cout << cosm.Get_O_r() << " " << cosm.Get_H0() << endl;

    //==============================================================================================
    // output visibility
    //==============================================================================================
    fname=path+"Vis.nr_no_match.DC_IV"+exten;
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
/*  */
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
    //==============================================================================================
    // find index with x~10 and compute mu at x~10
    //==============================================================================================
    double Tz0=cosm.TCMB(zs);
    double Tg0=Tz0*def_PDE_thermalization_Get_Tg_fac(), Te0=(1.0+Sz.y.back())*Tg0;
    //
    int index_x10=SPDE_D.yarr.size()-1;
    do index_x10--;
    while(SPDE_D.xarr[index_x10]*Tg0/Te0>=10.0);
    //
    double mu_x10=compute_mu(SPDE_D.xarr[index_x10], Sz.y[index_x10], Tg0, Te0);
    // use estimated value of mu0 instead of == 0
    if(Te_mode==3 || Te_mode==7){ mu_x10=1.401*Drho_rho; cout << " estimated mu== " << mu_x10 << endl; }

    //==============================================================================================
    // find index with x~5 and compute G(x) [used as criterion to shift temperature]
    //==============================================================================================
    int index_x5=SPDE_D.yarr.size()-1;
    do index_x5--;
    while(SPDE_D.xarr[index_x5]*Tg0/Te0>=5.0);
    double Gv5=SPDE_D.xarr[index_x5]*exp(-SPDE_D.xarr[index_x5])/pow(1.0-exp(-SPDE_D.xarr[index_x5]), 2);

    //==============================================================================================
    // output initial condition
    //==============================================================================================
    if(output_spec) output_solution(output_count++, temp_path, exten, zs, Tg0, Te0, SPDE_D.xarr, Sz.y);

    //==============================================================================================
	// save initial temperature and temperature difference
    //==============================================================================================
    double Tgin=def_PDE_thermalization_Get_Tg()/(1.0+zs);
    double Tglast=def_PDE_thermalization_Get_Tg()/(1.0+zs);
    double DTgin=(def_PDE_thermalization_Get_Tg()-def_PDE_thermalization_Get_Tz())/(1.0+zs);
    
    cout << " Entering PDE run. " << endl;

    //==============================================================================================
	// the main run
    //==============================================================================================
    int message_injection=0, last_reset=0, count_10=0;
    double zin=zs, zout=zs, dz, dzh=Get_def_PDE_Data().dzh;
    double dz_z_curr=dz_z, dsig_zh=fabs(dzh/z_h), Dz_fac=1.0;
    double eps_thresh=0.1, z_old=zs;
    do
    {
        // start with smaller steps initally
        if(zout>zs*min(0.98, 1.0 - 2*dz_z))
        {
            dz_z_curr=dz_z/20.0;
        }

        //================================================================================
        // if there is some quasi-instantaneous energy release: resolve well in z
        //================================================================================
        if(Te_mode==3 || Te_mode==7)
        {
            // to make sure one is not missing the peak of heating
            if(fabs(zout-z_h)<=1.3*dz_z*z_h) dz_z_curr=dsig_zh;
            
            if(fabs(zout-z_h)<=3.0*dzh)
            {
                dz_z_curr=dsig_zh/20.0;
                
                if(message_injection==0 && fabs(zout-z_h)<=3.0*dzh)
                {
                    cout << " beginning of energy injection epoch" << endl << endl;
                    message_injection=1;
                }
            }
            else if(message_injection==1)
            {
                cout << " end of energy injection epoch" << endl << endl;
                message_injection=2;
            }
        }
        
        //================================================================================
        // check if the difference between Te and Tg becomes large. If so, shift to new
        // reference blackbody and restart calculation
        //================================================================================
        double DTgcurr=def_PDE_thermalization_Get_DTg_eff_Num()/(1.0+zin);
        double eps=fabs(DTgcurr*(1.0+zin)/def_PDE_thermalization_Get_Tg()*Gv5/(1.0e-50+SPDE_D.yarr[index_x5]));
        
        //================================================================================
        // check if a smaller / large step-size is better
        //================================================================================
        if(zin<zs*0.9999)
        {
            double deps_dz=eps/(zin-z_old);
            double dz_est=-eps_thresh/fabs(deps_dz);
            Dz_fac=max(min(dz_est/dz, 1.5), 0.5);
            if(Dz_fac<1.1 && Dz_fac>0.9) Dz_fac=1.0;
            
            if(show_messages>=2) cout << " estimate " << dz_est << " " << dz << " " << Dz_fac << endl;
        }
        
        dz_z_curr=max(min(dz_z_curr*Dz_fac, 0.05), 1.0e-6);
        
        if(last_reset==0 && zs>5.0e+4 && zin!=zs)
        {
        	if(show_messages>=1) cout << " Eps = " << fabs(eps) << endl;
        	
        	if(zin>=5.0e+4 && fabs(eps)>=eps_thresh)
            {
                reset_CMB_temperature(SPDE_D.xarr, Sz, tols, ODE_Solver_info_PDE, 1);
                z_old=zin;
            }
            else if(zin<5.0e+4 && zin>1.0e+4)
            {
                reset_CMB_temperature(SPDE_D.xarr, Sz, tols, ODE_Solver_info_PDE, 1);
                Tglast=def_PDE_thermalization_Get_Tg()/(1.0+zin);
                if(count_10==5) last_reset=1;
                z_old=zin;
                count_10++;
            }
            else if(zin<1.0e+4) last_reset=2;
        }
        
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z_curr*zin;
        zout=max(ze, zin+dz);
        
        double Dzm=fabs(dz);      // maximal and minimal set;
        double Dzl=fabs(dz)/30;   // usually enough to just use dz

        if(show_messages>=2)
            cout << " dz_z_curr = " << dz_z_curr << " dz_z = " << dz_z
                 << " Dzm = " << Dzm << " Dzl = " << Dzl << " dsig_zh= " << dsig_zh << endl;
        
        //================================================================================
        // do time-step
        //================================================================================
        ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, Dzl, Dzm, Sz, 
                                             ODE_Solver_info_PDE, 1, 0);
        
        //================================================================================
        // approximate update for ye-parameter
        //================================================================================
        update_ye(zout, dz);
        
        //================================================================================
        double Tz=cosm.TCMB(zout);
        double Tg=Tz*def_PDE_thermalization_Get_Tg_fac(), Te=(1.0+Sz.y.back())*Tg;
        double y_lower=Sz.y[0];
        double y_upper=Sz.y[Sz.y.size()-2];
        double ye=def_PDE_thermalization_Get_ye();
        double Dye=def_PDE_thermalization_Get_Dye();
        double yg=def_PDE_thermalization_Get_yg();
        
        //================================================================================
        if(show_messages>=3) 
            cout << " " << zs << " --> " << zout << " # " << output_count 
                 << " " << y_lower << " " << y_upper 
                 << " " << Sz.y.back() << " " << Te
                 << scientific
                 << "\n Teff = " << def_PDE_thermalization_Get_Tg_eff()
                 << " TeffN = " << def_PDE_thermalization_Get_Tg_eff_Num()
                 << " Tgin = " << Tgin
                 << " Tz  = " << Tz
                 << "\n DTgin = " << DTgin << " DTgcurr = " << DTgcurr
                 << endl;

        //================================================================================
        // write results (for all output times)
        //================================================================================
        if(output_rho)
        {
            double Tg_eff=def_PDE_thermalization_Get_Tg_eff();
            
            rho_file << zout 
                     << " " << Te 
                     << " " << Te/Tg-1.0 << " " << fabs(Te/Tg-1.0) 
                     << " " << Tg_eff 
                     << " " << Tg_eff/Tg-1.0 << " " << fabs(Tg_eff/Tg-1.0) 
                     << endl;

            rho_z_file << zout
                       << " " << Te 
                       << " " << Te/Tz-1.0 << " " << fabs(Te/Tz-1.0)
                       << " " << Tg_eff 
                       << " " << Tg_eff/Tz-1.0 << " " << fabs(Tg_eff/Tz-1.0)
                       << " " << ye << " " << Dye << " " << yg
                       << " " << compute_mu(SPDE_D.xarr[index_x10], Sz.y[index_x10], Tg, Te)
                       << " " << compute_mu(SPDE_D.xarr[index_x10], Sz.y[index_x10], Tg, Te)/mu_x10
                       << endl;
        }
        
        //================================================================================
        // write spectral distortion
        //================================================================================
        if(output_spec && !(output_count%output_step_spec))
        {
            output_solution(output_count, temp_path, exten, zout, Tg, Te, SPDE_D.xarr, Sz.y);
            output_solution_with_analytics(output_count, temp_path, exten, zout, Tg, Te, SPDE_D.xarr, Sz.y, cosm);
        }

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(output_count%GR_output_step) && out_put_GRACE && GraceIsOpen()) 
            
            output_Grace(zout, write_to_disk_GRACE, SPDE_D.xarr, Sz.y, 
                         exten, output_count, Te_mode, temp_path);
#endif
        
        output_count++;
        
        if(show_messages>=2) cout << endl;

        zin=zout;
    }
    while(zout>ze);

    //==============================================================================================
	// do last output
    //==============================================================================================
    double Tg=cosm.TCMB(zout)*def_PDE_thermalization_Get_Tg_fac(), Te=(1.0+Sz.y.back())*Tg;

    ofstream Dn_file;
    fname=path+"Dn"+exten;
    Dn_file.open(fname.c_str());
    Dn_file.precision(16);
    
    output_solution(Dn_file, zout, Tg, Te, SPDE_D.xarr, Sz.y);

    //==============================================================================================
    // pass back some info
    //==============================================================================================
    double Jfunc=compute_mu(SPDE_D.xarr[index_x10], Sz.y[index_x10], Tg, Te)/mu_x10;
    results.push_back(Jfunc);

    if(Te_mode==7) output_Greens(path, exten, zs, z_h, zout,
                                 Tg, Te, cosm.TCMB(zout),
                                 Tgin*(1.0+zout), Tglast*(1.0+zout),
                                 def_PDE_thermalization_Get_Tg_eff(),
                                 def_PDE_thermalization_Get_Tg_eff_Num(),
                                 // distortion visibility function
                                 //def_PDE_thermalization_Get_DG31_G31()/Drho_rho,
                                 def_PDE_thermalization_Get_Drho_rho_d()/Drho_rho,
                                 SPDE_D.xarr, Sz.y);
    
    //==============================================================================================
	// Flush the output buffer and close Grace 
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(out_put_GRACE && GraceIsOpen()) GraceClose();
#endif
    
    if(output_rho){ rho_file.close();  rho_z_file.close(); }
    Dn_file.close();
    
    //==============================================================================================
	// reset global pointers
    //==============================================================================================
    SPDE_ptr=NULL;
    PDE_ptr=NULL;
    
    return;
}

//==================================================================================================
//
// Solve the thermalization problem for energy release from acoustic modes
//
//==================================================================================================
#include "./Solve_PDE.CKS.cpp"

//==================================================================================================
//==================================================================================================
