//==================================================================================================
//
// Solve the thermalization problem for given initial spectrum
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Feb  2018
//
//--------------------------------------------------------------------------------------------------
// Comment: comparing to CS2012, Tz plays the role of TCMB and Tg plays the role of Tz (i.e., the
// background blackbody that was set initially [Tg < Tz for energy release cases]). One should
// probably go through the code and change that...
//==================================================================================================
// 11.02.2018: added structures to communicate run-parameters
// 08.11.2017: memory was wasted when resetting Tg [JC]
// 05.06.2015: tidied code up; created extra file for special output functions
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
#include "compute_Te.h"
#include "Spectral_functions.h"
#include "analytic_solutions.h"
#include "Greens_function_nu.h"
#include "Solve_PDE.h"

//==================================================================================================
// for atomic source term
//==================================================================================================
#include "define_PDE_Atomic_Source_term.h"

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
//
// General control of runs
//
//==================================================================================================
void Set_verbosity_PDE_Solver(int v){ show_messages=v; return; }
void Silence_PDE_Solver(){ show_messages=0; return; }

//--------------------------------------------------------------------------------------------------
// run parameters for solver
//--------------------------------------------------------------------------------------------------
struct Run_parameters_PDE
{
    bool do_temperature_shift;      // default == 1
    double eps_thresh;              // default == 0.5, threshold for temperature shifting
    int em_mode;                    // default == 0, mode< 0: emission off;
                                    //               mode==0: DC+BR; mode==1: DC; mode==2: BR;
    bool do_fine_start;             // default == 0
};

Run_parameters_PDE RP={0, 0.5, 0, 0};

void Do_careful_initial_part()      // if set, then the inital 0.02 of redshift range are sampled
                                    // very finely. This can be required for high accuracy
{
    RP.do_fine_start=0;
    return;
}
void No_careful_initial_part(){ RP.do_fine_start=0; return; }

void Do_temperature_shift(){ RP.do_temperature_shift=1; return; }
void No_temperature_shift(){ RP.do_temperature_shift=0; return; }

//==================================================================================================
// different modules for this part of the code
//==================================================================================================
#include "./Solve_PDE_setup_grid.cpp"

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
    vector<double> xarr, yarr;
};

//==================================================================================================
//
// these pointers are set in the main solver call and are used by
// void fcn_jac_PDE and void fcn_jac_PDE_CKS
//
//==================================================================================================
Solution_PDE_Data *Sol_ptr=NULL;
PDE_Stepper_Data *PDE_ptr=NULL;

//==================================================================================================
void init_PDE_memory_and_grid(Solution_PDE_Data &Sol, double xmin, double xmax, int npts)
{    
    //==============================================================
    // prepare grid
    //==============================================================
    //init_PDE_xarr_log(Sol.xarr, xmin, xmax, npts);
    //init_PDE_xarr_log_linear_dens(Sol.xarr, xmin, xmax, npts);
    //init_PDE_xarr_log_linear(Sol.xarr, xmin, xmax, npts);
    init_PDE_xarr_log_linear_linear(Sol.xarr, xmin, xmax, npts);
    
    //==============================================================
    // allocate memory
    //==============================================================
    Sol.npts=(int)Sol.xarr.size();
    Sol.yarr.resize(Sol.npts, 1.0e-300);
    
    return;
}

//==================================================================================================
void init_PDE_memory_and_grid_phot_inj(Solution_PDE_Data &Sol,
                                       double xmin, double x0, double xmax, int npts)
{
    //==============================================================
    // prepare grid without line
    //==============================================================
    int n_line=500;
    init_PDE_xarr_log_linear_linear(Sol.xarr, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log(Sol.xarr, xmin, xmax, npts-n_line);
    //init_PDE_xarr_log_linear(Sol.xarr, xmin, xmax, npts-n_line);
    
    //==============================================================
    // add grid points around line
    //==============================================================
    vector<double> xline(n_line);
    init_xarr(max(xmin, x0/2.0), min(xmax, x0*2.0), &xline[0], n_line, 0, 0);

    vector<double>::iterator it = Sol.xarr.begin();
    for(int k=0, j=0; k<npts-1; k++)
    {
        if(Sol.xarr[k]==xline[j])
            Sol.xarr.insert(it+k+1, xline[j++]*(1.0+1.0e-14));
        
        if(Sol.xarr[k]<xline[j] && Sol.xarr[k+1]>xline[j])
            Sol.xarr.insert(it+k+1, xline[j++]);

        it = Sol.xarr.begin();
    }
    
    //Sol.xarr.clear();
    //init_PDE_xarr_log(Sol.xarr, xmin, xmax, npts);
    
    //==============================================================
    // allocate memory
    //==============================================================
    Sol.npts=(int)Sol.xarr.size();
    Sol.yarr.resize(Sol.npts, 1.0e-300);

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
    
    //for(int i=0; i<np-1; i++) tols.abs[i]=1.0e-16*nbb_func(xarr[i]);
    //tols.abs[0]=tols.abs[np-2]=1.0e-10;
    tols.rel[np-1]=1.0e-4;
    tols.abs[np-1]=1.0e-20;

    for(int i=10; i<np-10; i++)
    {
        tols.rel[i]=1.0e-4;
        tols.abs[i]=1.0e-10*nbb_func(xarr[i]);
        //tols.abs[i]=1.0e-20*nbb_func(xarr[i]);

/*        if(xarr[i]>0.1 && xarr[i]<15.0)
        {
            tols.rel[i]=1.0e-4;
            tols.abs[i]=1.0e-20*nbb_func(xarr[i]);
        }

        if(xarr[i]>1.0e-4 && xarr[i]<1.0e-3)
        {
            tols.rel[i]=1.0e-3; // normal setting
            tols.abs[i]=1.0e-20*nbb_func(xarr[i]);
        }
*/
 /*       if(xarr[i]>80.0 && xarr[i]<100.0)
        {
            tols.rel[i]=1.0e-3;
            tols.abs[i]=1.0e-20*nbb_func(xarr[i]);
        }
*/
    }
    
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
    if(!ifile)
    {
        cerr << " load_energy_injection_history:: file " << filename << " was not found" << endl;
        exit(1);
    }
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
        // comment JC: might have to do finer resolution for Greens function cases
        ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, 0.001*zin, Sz_e, ODE_Solver_info_PDE_e);
        
        //cout << zout << " " << Sz_e.y[0] << " " << Sz_e.y[1] << " " << Sz_e.y[2] << endl;
        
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
// to output methods for solution, Green's function, approximiations and special functions
//
//==================================================================================================
// most important functions: output_solution, output_Greens, output_Greens_nu
//                           output_fz_functions, output_solution_with_analytics
//--------------------------------------------------------------------------------------------------
#include "./Solve_PDE_outputs.cpp"

//==================================================================================================
//
// to compute solution for spectrum
//
//==================================================================================================
void fcn_jac_PDE(int *neq, double *z, double *y, double *f, int col)
{
    for(int k=0; k<*neq-1; k++) Sol_ptr->yarr[k]=y[k];
    
    PDE_CODE_def(*neq, *z, Sol_ptr->xarr, Sol_ptr->yarr, y[*neq-1], *PDE_ptr, f, col);
    //PDE_CODE_def_no_Drho(*neq, *z, Sol_ptr->xarr, Sol_ptr->yarr, y[*neq-1], *PDE_ptr, f, col);
    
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
    reinitialize_PDE_def_vars(xa, Sz.y, Sz.z, show_mess);
    
    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    Sz.y[Sz.y.size()-1]=define_PDE::Get_Drhoe();
    
    clear_SolverData(ODE_Solver_info_PDE); // memory was wasted when resetting Tg [JC: Nov 8th 2017]
    ODE_Solver_info_PDE.Snewptr=NULL;
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE, 0);

    return;
}

//==================================================================================================
//
// step-size control
//
//==================================================================================================
int glob_message_injection=0;

double set_dz_step(double zs, double zin, double zlast_Tshift, double dz_z, double dz_z_curr,
                   double dz, double zout, double eps, double eps_thresh, bool do_fine_start,
                   const inputs_PDE_def &inp_def_PDE)
{
    int hmode=inp_def_PDE.heating_mode;
    
    //================================================================================
    // start with smaller steps initally [if wanted / needed]
    //================================================================================
    if(do_fine_start && zout>zs*min(0.98, 1.0 - 2*dz_z) && hmode!=9)
    {
        //dz_z_curr=dz_z/20.0; // very safe. This was used previously
        dz_z_curr=dz_z/5.0;
    }
    
    //================================================================================
    // if there is some quasi-instantaneous energy release: resolve well in z
    //================================================================================
    if(hmode==3 || hmode==7)
    {
        double z_h=inp_def_PDE.z_h, dzh=inp_def_PDE.dzh, dsig_zh=fabs(dzh/z_h);

        // to make sure one is not missing the peak of heating
        if(fabs(zout-z_h)<=1.3*dz_z*z_h) dz_z_curr=dsig_zh;
        
        if(fabs(zout-z_h)<=3.0*dzh)
        {
            dz_z_curr=dsig_zh/20.0;
            
            if(glob_message_injection==0 && fabs(zout-z_h)<=3.0*dzh)
            {
                cout << " beginning of energy injection epoch" << endl << endl;
                glob_message_injection=1;
            }
        }
        else if(glob_message_injection==1)
        {
            cout << " end of energy injection epoch" << endl << endl;
            glob_message_injection=2;
        }
    }
    
    //================================================================================
    // sample finely at the initial stages for delta(x-x0) injection. This criterion
    // is based on the y-parameter.
    //================================================================================
    if(hmode==9)
        dz_z_curr=max(0.1*define_PDE::Get_yg(), 1.0e-3)/define_PDE::Get_dyg_dlnz();
    
    //================================================================================
    // sample finely around Helium recombination era
    //================================================================================
    //if(inp_SPDE.include_Atomic_Source_term && zout<=1.0e+4 && zout>=1.0e+3)
    //    dz_z_curr=min(dz_z_curr, 0.005);
 
    //================================================================================
    // check if a smaller / larger step-size is better. This uses the dependence on
    // the speed at which the temperature shift increases as criterion
    //================================================================================
    double Dz_fac=1.0;
    if(zin<zs*0.9999 && hmode!=9 && zin!=zlast_Tshift)
    {
        double deps_dz=eps/(zin-zlast_Tshift);
        double dz_est=-eps_thresh/fabs(deps_dz);
        Dz_fac=max(min(dz_est/dz, 1.5), 0.5);
        if(Dz_fac<1.1 && Dz_fac>0.9) Dz_fac=1.0;
        
        if(show_messages>=2) cout << " estimated Dz " << dz_est << " " << dz << " " << Dz_fac << endl;
    }
    
    dz_z_curr=max(min(dz_z_curr*Dz_fac, 0.05), dz_z); // for 0.1 there is noise around z~2x10^3?
    
    //if(inp_def_PDE.include_Atomic_Source_term && zout<1.4e+3) dz_z_curr=0.005;
    
    return dz_z_curr;
}

//==================================================================================================
//
// call solver to get solutions at different redshifts
//
//    mode==0: no extra heating;   mode==1: DM annihilation;
//    mode==2: decaying particles; mode==3: quasi-instantaneous injection
//    mode==4: damping of acoustic waves; mode==5: tabulated energy injection history
//    mode==6: const mu=1.4 Drho/rho at zi
//    mode==7: delta-function energy release to determine Greens-function
//    mode==8: open mode at this point
//    mode==9: photon injection Greens function with initial setting
//
//==================================================================================================
void Solve_Thermalization_Problem(inputs_Solve_PDE &inp_SPDE, Cosmos &cosm,
                                  vector<double> &results)
{
    int hmode=inp_SPDE.heating_mode;
    double zs=inp_SPDE.zs, ze=inp_SPDE.ze;
    
    // copy input data
    inputs_PDE_def startup(inp_SPDE);
    
    //output_special_functions(cosm, path, addname);  // [JC: defined in "./Solve_PDE_outputs.cpp"]
    
    //==============================================================================================
    // general variables
    //==============================================================================================
    int output_count=0;
    const double dz_z=3.0e-4; double Drho_rho=1.0e+300;
    
    bool solve_g_eng=1;                         // solve overall energy release energetics first
                                                // or not. Below, this is automatically deactivated
                                                // for hmode==6 and hmode==9.
    bool output_rho =1;                         // overall rho_gamma and also f(z) functions
    bool output_spec=inp_SPDE.Grace_file_save;  // output spectrum to file (folder ./temp/Sol/)
    int output_step_spec=1;                     // defines steps between outputs to limit file number
    
    //==============================================================================================
	// output for Grace
    //==============================================================================================
#ifdef GRACE_DEFINED
	bool output_GRACE=inp_SPDE.Grace_video;         // to show movie or not
    bool write_JPEG_GRACE=inp_SPDE.Grace_JPEG_save; // write files to disk (in ./temp/JPEG/)
	int GR_output_step=1;                           // how many steps are shown in movie
#endif
    
    //==============================================================================================
    // extension for filename
    //==============================================================================================
    string path=inp_SPDE.path, exten="";
    
    if(hmode==0) exten=".cooling";
    else if(hmode==1) exten+=".annihilation";
    else if(hmode==2) exten+=".decay";
    else if(hmode==3) exten+=".delta";
    else if(hmode==4) exten+=".acoustic";
    else if(hmode==5) exten+=".loaded";
    else if(hmode==6) exten+=".const_mu";
    else if(hmode==7){ exten+=".Greens"; }
    else if(hmode==9){ exten+=".Greens_nu"; }
    else
    { 
        cout << " Solve_Thermalization_Problem :: this runmode does not exist. Exiting." << endl; 
        exit(0);
    } 
    
    exten+=".PDE_ODE";
    exten+=inp_SPDE.addname;
    string temp_path="";
    
    //==============================================================================================
    // Setup memory and initial grid, as well as the PDE solver
    //==============================================================================================
    Solution_PDE_Data Sol_D;
    PDE_Stepper_Data PDE_D;
    
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info_PDE;
    
    if(hmode!=9) init_PDE_memory_and_grid(Sol_D, inp_SPDE.xmin, inp_SPDE.xmax, inp_SPDE.npts);
    else init_PDE_memory_and_grid_phot_inj(Sol_D, inp_SPDE.xmin, inp_SPDE.xinj, inp_SPDE.xmax, inp_SPDE.npts);
    
    init_PDE_Solver(Sol_D.xarr, 1, PDE_D, Sz, tols);
    
    //==============================================================================================
    // to use these functions in fcn for ODE def
    //==============================================================================================
    Sol_ptr=&Sol_D;
    PDE_ptr=&PDE_D;
    
    //==============================================================================================
	// load dQ/dz/rho from file
    //==============================================================================================
    // pass on interpolation information for external heating function
    if(hmode==5) startup.mem_index_heating=load_energy_injection_history(inp_SPDE.heating_file_name);
    
    if(hmode==6 || hmode==9) solve_g_eng=0;

    //==============================================================================================
    // Solve for total energetics
    //==============================================================================================
    if(solve_g_eng)
    {
        initialze_PDE_def_vars(RP.em_mode, Sol_D.xarr, Sol_D.yarr, cosm, startup, Drho_rho, 0, 0);
        
        Drho_rho=Solve_global_energetics(zs, ze, cosm, exten, temp_path);
    }
    
    //==============================================================================================
    // Setup initial variables for PDE setup routine; here also the initial spectrum is computed.
    // The initial spectrum depends on the chosen runmode.
    //==============================================================================================
    initialze_PDE_def_vars(RP.em_mode, Sol_D.xarr, Sol_D.yarr, cosm, startup, Drho_rho, 0, 1);
    
    //==============================================================================================
    // to access all initial data set for PDE problem (defined in define_PDE.h)
    //==============================================================================================
    inputs_PDE_def settings=Get_inputs_PDE_Data();
    
    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    Sz.z=zs;
    for(int i=0; i<(int)Sol_D.yarr.size(); i++) Sz.y[i]=Sol_D.yarr[i];
    Sz.y[Sz.y.size()-1]=define_PDE::Get_Drhoe();
    
    ODE_Solver_info_PDE.Snewptr=NULL;
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE, 0);
    
    //==============================================================================================
	// prepare grace output
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE) prepare_Grace(write_JPEG_GRACE);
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
    // find index with x~10 and compute mu at x~10
    //==============================================================================================
    double T0=cosm.TCMB(0);
    double Tz0=cosm.TCMB(zs);
    double Tg0=Tz0*define_PDE::Get_Tg_fac(), Te0=(1.0+Sz.y.back())*Tg0;
    //
    int index_x10=Sol_D.yarr.size()-1;
    do index_x10--;
    while(Sol_D.xarr[index_x10]*Tg0/Te0>=10.0);
    //
    double mu_x10=compute_mu(Sol_D.xarr[index_x10], Sz.y[index_x10], Tg0, Te0);
    // use estimated value of mu0 instead of == 0
    if(hmode==3 || hmode==7){ mu_x10=1.401*Drho_rho; cout << " estimated mu== " << mu_x10 << endl; }

    //==============================================================================================
    // find index with x~5 and compute G(x=5) [used as criterion to shift temperature]
    //==============================================================================================
    int index_x5=Sol_D.yarr.size()-1;
    do index_x5--;
    while(Sol_D.xarr[index_x5]*Tg0/Te0>=5.0);
    double Gv5=nG_func(Sol_D.xarr[index_x5]);  // x exp(x)/(exp(x)-1)^2

    //==============================================================================================
    // output initial condition
    //==============================================================================================
    if(output_spec)
        output_solution(output_count++, temp_path, exten, zs, 0, T0, Tg0, Te0, Sol_D.xarr, Sz.y);

    //==============================================================================================
    // output to grace (JPEG)
    //==============================================================================================
#ifdef GRACE_DEFINED
    if (!(output_count%GR_output_step) && output_GRACE && GraceIsOpen())
        
        output_Grace(zs, write_JPEG_GRACE,
                     Sol_D.xarr, Sz.y,
                     Sol_D.xarr, Sz.y, Sz.y,
                     exten, output_count, hmode, temp_path);
#endif

    //==============================================================================================
	// save initial temperatures and temperature difference
    //==============================================================================================
    double Tgin0  =define_PDE::Get_Tg()/(1.0+zs);
    double Tglast0=define_PDE::Get_Tg()/(1.0+zs);
    double DTgin0=(define_PDE::Get_Tg()-define_PDE::Get_Tz())/(1.0+zs);
    
    cout << " Entering PDE run. " << endl;
    
    //==============================================================================================
    // arrays for atomic transition spectrum
    //==============================================================================================
    vector<double> xat_arr, Dn_atomic, Dn_atomic_S;
    Evolve_Atomic_line_spectrum_Solver_Info Dn1_Solver_Data(800, Sol_D.xarr[0], Sol_D.xarr.back());
    
    //==============================================================================================
	// the main run
    //==============================================================================================
    int last_reset=0, count_T_reset=0;
    double zin=zs, zout=zs, dz=0.0, dz_z_curr=dz_z;
    double z_last_Tshift=zs;
    do
    {
        //================================================================================
        // check if the difference between Te and Tg becomes large. If so, shift to new
        // reference blackbody and restart calculation
        //================================================================================
        double DTgcurr0=define_PDE::Get_DTg_eff_N()/(1.0+zin);
        double eps=fabs(DTgcurr0*(1.0+zin)/define_PDE::Get_Tg()*Gv5/(1.0e-50+Sol_D.yarr[index_x5]));
        
        //================================================================================
        // remove temperature shift if deemed best
        //================================================================================
        if(last_reset==0 && zs>5.0e+4 && zin!=zs && RP.do_temperature_shift)
        {
            if(show_messages>=1) cout << " eps = " << fabs(eps) << endl;
            
            if(zin>=8.0e+4 && fabs(eps)>=RP.eps_thresh)
            {
                reset_CMB_temperature(Sol_D.xarr, Sz, tols, ODE_Solver_info_PDE, 1);
                z_last_Tshift=zin;
            }
            else if(zin<8.0e+4 && zin>5.0e+4)
            {
                reset_CMB_temperature(Sol_D.xarr, Sz, tols, ODE_Solver_info_PDE, 1);
                Tglast0=define_PDE::Get_Tg()/(1.0+zin);
                if(count_T_reset++ == 5) last_reset=1;
                z_last_Tshift=zin;
            }
            else if(zin<=5.0e+4) last_reset=2;
        }

        //================================================================================
        // find optimal dz
        //================================================================================
        dz_z_curr=set_dz_step(zs, zin, z_last_Tshift, dz_z, dz_z_curr, dz, zout,
                              eps, RP.eps_thresh, RP.do_fine_start, settings);

        //================================================================================
        // set redshift variables
        //================================================================================
        dz=-dz_z_curr*zin;
        zout=max(ze, zin+dz);

        //double Dzm=fabs(dz)/4.0;      // maximal and minimal step;
        double Dzm=fabs(dz)/1.0;      // maximal and minimal step;
        double Dzl=fabs(dz)/80.0;     // usually enough to just use dz

        if(show_messages>=2)
            cout << scientific << " zout= " << zout
                 << " dz_z_curr = " << dz_z_curr << " dz_z = " << dz_z
                 << " Dzm = " << Dzm << " Dzl = " << Dzl
                 << " dsig_zh= " << settings.sig_h/settings.z_h << endl;
        
        if(show_messages>=1)
            cout << scientific << " DN/N= " << define_PDE::Get_DG21_G21()
                 << " Drho/rho= " << define_PDE::Get_DG31_G31()
                 << " Tg= " << define_PDE::Get_Tg() << endl;
        
        //================================================================================
        // do time-step. This really is where all the action is happening
        //================================================================================
        ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, Dzl, Dzm, Sz,
                                             ODE_Solver_info_PDE, 1, 0);
        
        //================================================================================
        // approximate update for ye-parameter & Gi integrals
        //================================================================================
        update_ye(zout, dz);
        update_DGi_Integrals(Sol_D.xarr, Sz.y, PDE_D.LG.Int_li);

        //================================================================================
        double Tz=cosm.TCMB(zout);
        double Tg=define_PDE::Get_Tg(), Te=(1.0+Sz.y.back())*Tg;
        double y_lower=Sz.y[0];
        double y_upper=Sz.y[Sz.y.size()-2];
        double ye=define_PDE::Get_ye();
        double Dye=define_PDE::Get_Dye();
        double yg=define_PDE::Get_yg();
        
        //================================================================================
        if(show_messages>=3) 
            cout << " " << zs << " --> " << zout << " # " << output_count
                 << " " << y_lower << " " << y_upper 
                 << " " << Sz.y.back() << " " << Te
                 << scientific
                 << "\n Teff = " << define_PDE::Get_Tg_eff_rho()
                 << " TeffN = " << define_PDE::Get_Tg_eff_N()
                 << " Tgin0 = " << Tgin0 << " Tglast0 " << Tglast0
                 << " Tz0  = " << Tz/(1.0+zout)
                 << "\n DTgin0 = " << DTgin0 << " DTgcurr0 = " << DTgcurr0
                 << endl;

        cout << "\n ====================================================="
             << "===================================================== \n" << endl;
        
        cout << " z= " << zout
             << " DG21_G21= " << define_PDE::Get_DG21_G21()
             << " DG31_G31= " << define_PDE::Get_DG31_G31()
             << " xinj= " << settings.xinj << endl;
        cout << " DT_Tg_shift= " << define_PDE::Get_DT_Tg_shift_tot()
             << " DTg_Tz_in= " << define_PDE::Get_DTg_Tz_i()
             << " DTg_N_Tz_in= " << define_PDE::Get_DTg_N_Tz_i()
             << " DN_N_i= " << settings.DN_N_inj << endl;
        
        cout << "\n ====================================================="
             << "===================================================== " << endl;
        
        //wait_f_r();
        
        //================================================================================
        // write results (for all output times)
        //================================================================================
        if(output_rho)
        {
            double Tg_eff=define_PDE::Get_Tg_eff_rho();
            
            rho_file << zout 
                     << " " << Te 
                     << " " << Te/Tg-1.0 << " " << fabs(Te/Tg-1.0) 
                     << " " << Tg_eff 
                     << " " << Tg_eff/Tg-1.0 << " " << fabs(Tg_eff/Tg-1.0)
                     << " " << cosm.Xe(zout) << " " << cosm.X1s(zout)
                     << " " << cosm.NH(zout)*cosm.Xe(zout)*cosm.Xp(zout)
                                *exp(57887.5/(1.0+zout))/(1.08591e+16*pow(1.0+zout, 1.5))
                     << endl;

            rho_z_file << zout
                       << " " << Te 
                       << " " << Te/Tz-1.0 << " " << fabs(Te/Tz-1.0)
                       << " " << Tg_eff 
                       << " " << Tg_eff/Tz-1.0 << " " << fabs(Tg_eff/Tz-1.0)
                       << " " << ye << " " << Dye << " " << yg
                       << " " << compute_mu(Sol_D.xarr[index_x10], Sz.y[index_x10], Tg, Te)
                       << " " << compute_mu(Sol_D.xarr[index_x10], Sz.y[index_x10], Tg, Te)/mu_x10
                       << endl;
        }
        
        //================================================================================
        // write spectral distortion
        //================================================================================
        if(output_spec && !(output_count%output_step_spec))
        {
            output_solution(output_count, temp_path, exten, zout,
                            yg, T0, Tg, Te, Sol_D.xarr, Sz.y);
            
            output_solution_with_analytics(output_count, temp_path, exten,
                                           zout, Tg, Te, Sol_D.xarr, Sz.y, cosm);
        }

        //================================================================================
        // compute atomic source term and write output to file
        //================================================================================
        if(inp_SPDE.include_Atomic_Source_term) // && zin<1.0e+6 && zin>700.0)
        {
            Evolve_Atomic_line_spectrum(zout, Te, Tg, Sol_D.xarr, Sz.y, cosm,
                                        inp_SPDE.nShells, inp_SPDE.bb_trans, inp_SPDE.fb_trans,
                                        Dn1_Solver_Data, xat_arr, Dn_atomic, Dn_atomic_S);
        }

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(output_count%GR_output_step) && output_GRACE && GraceIsOpen())
            
            output_Grace(zout, write_JPEG_GRACE,
                         Sol_D.xarr, Sz.y,
                         xat_arr, Dn_atomic, Dn_atomic_S,
                         exten, output_count, hmode, temp_path);
#endif
        
        output_count++;
        
        if(show_messages>=2) cout << endl;

        zin=zout;
    }
    while(zout>ze);

    //==============================================================================================
	// do last output
    //==============================================================================================
    double Tg=define_PDE::Get_Tg(), Te=(1.0+Sz.y.back())*Tg;

    ofstream Dn_file;
    fname=path+"Dn"+exten;
    Dn_file.open(fname.c_str());
    Dn_file.precision(16);
    
    output_solution(Dn_file, zout, define_PDE::Get_yg(), T0, Tg, Te, Sol_D.xarr, Sz.y);

    //==============================================================================================
    // pass back some info
    //==============================================================================================
    double Jfunc=compute_mu(Sol_D.xarr[index_x10], Sz.y[index_x10], Tg, Te)/mu_x10;
    results.push_back(Jfunc);

    //==============================================================================================
    if(hmode==7) output_Greens(path, exten, zs, settings.z_h, zout,
                                 T0, Tg, Te, cosm.TCMB(zout),
                                 define_PDE::Get_Tg_eff_rho(),
                                 define_PDE::Get_Tg_eff_N(),
                                 // distortion visibility function
                                 //define_PDE::Get_DG31_G31()/Drho_rho,
                                 define_PDE::Get_Drho_rho_d()/Drho_rho,
                                 Sol_D.xarr, Sz.y);

    //==============================================================================================
    if(hmode==9)
    {
        double x0=settings.xinj;
        output_Greens_nu(path, exten, zs, x0, zout,
                         T0, Tg, Te, cosm.TCMB(zout),
                         define_PDE::Get_Tg_eff_rho(),
                         define_PDE::Get_Tg_eff_N(),
                         // distortion visibility function
                         //define_PDE::Get_DG31_G31()/Drho_rho,
                         define_PDE::Get_Drho_rho_d()/Drho_rho,
                         Drho_rho,
                         Sol_D.xarr, Sz.y);
        
        double DN_N_shift=3.0*define_PDE::Get_DT_Tg_shift_tot();
        double DN_N_f    =3.0*define_PDE::Get_DT_Tg_shift_tot()
                             +define_PDE::Get_DG21_G21();
        
        double Drho_rho_shift=4.0*define_PDE::Get_DT_Tg_shift_tot();
        double Drho_rho_f    =4.0*define_PDE::Get_DT_Tg_shift_tot()
                                 +define_PDE::Get_DG31_G31();
        
        cout << "\n ====================================================="
             << "===================================================== \n" << endl;

        cout << " DN_N_shift= " << DN_N_shift << " DN_N_f " << DN_N_f
             << " J_N= " << DN_N_f/settings.DN_N_inj << endl;
        cout << " Drho_rho_shift= " << Drho_rho_shift << " Drho_rho_f " << Drho_rho_f
             << " J_rho_tot= " << Drho_rho_f/Drho_rho
             << " J_dist = " << define_PDE::Get_Drho_rho_d()/settings.Drho_rho_inj << endl;
        
        cout << " DG21_G21= " << define_PDE::Get_DG21_G21()
             << " DG31_G31= " << define_PDE::Get_DG31_G31() << endl;
        cout << " DT_Tg_shift= " << define_PDE::Get_DT_Tg_shift_tot()
             << " DTg_Tz_in= " << define_PDE::Get_DTg_Tz_i()
             << " DN_N_i= " << settings.DN_N_inj
             << " Drho_rho_i= " << settings.Drho_rho_inj << endl;

        cout << "\n ====================================================="
             << "===================================================== " << endl;
        
        results.push_back(DN_N_f/settings.DN_N_inj);
        results.push_back(Drho_rho_f/settings.Drho_rho_inj);
        results.push_back(define_PDE::Get_Drho_rho_d()/settings.Drho_rho_inj);
        results.push_back((Drho_rho_f-(4.0/3.0)*DN_N_f)/settings.Drho_rho_inj);
    }
    
    //==============================================================================================
	// wait before shutting everything down
    //==============================================================================================
    wait_f_r(" reached final redshift ");
    
    //==============================================================================================
	// Flush the output buffer and close Grace 
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE && GraceIsOpen()) GraceClose();
#endif
    
    if(output_rho){ rho_file.close();  rho_z_file.close(); }
    Dn_file.close();
    
    //==============================================================================================
	// reset global pointers
    //==============================================================================================
    clear_SolverData(ODE_Solver_info_PDE);
    Sol_ptr=NULL;
    PDE_ptr=NULL;

    return;
}

//==================================================================================================
void Solve_Thermalization_Problem(inputs_Solve_PDE &inp_SPDE, Cosmos &cosm)
{
    vector<double> results;
    Solve_Thermalization_Problem(inp_SPDE, cosm, results);
    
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
