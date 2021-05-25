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
// 31.03.2019: some cosmetic changes after significant improvements of ODE solver
// 29.05.2018: tidied up code into sub-files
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
#include "ODE_solver.h"
#include "PDE_solver.h"
#include "define_PDE.h"
#include "compute_Te.h"
#include "Spectral_functions.h"
#include "analytic_solutions.h"
#include "Greens_function_nu.h"
#include "Solve_PDE.h"
#include "Solution_handling.h"

//==================================================================================================
// for atomic source term
//==================================================================================================
#include "define_PDE_Atomic_Source_term.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;
using namespace ODE_solver;

void fcn_jac_PDE(int *neq, double *z, double *y, double *f, int col, void *p);

//==================================================================================================
//
// Structures that are used by void fcn_jac_PDE and void fcn_jac_PDE_CKS
//
//==================================================================================================
struct ODE_PDE_info
{
    Solution_Data Sol_D;
    vars_PDE_def V;
    Solver_data_setup SD;
};

//==================================================================================================
//
// to communicate solution info to output
//
//==================================================================================================
struct General_Solution_info
{
    double z;
    double T0, Tz, Tg, Te;
    double ye, yg, Dye;
    double DN_N_ints, Drho_rho_ints;

    General_Solution_info(double T0)
    {
        this->T0=T0;
        ye=yg=Dye=0.0;
    }

    //==============================================================================================
    void update(double zn, const vars_PDE_def &DEF)
    {
        z=zn;
        Tz=DEF.Get_Tz();
        Tg=DEF.Get_Tg();
        Te=DEF.Get_Te();

        ye=DEF.Get_ye();
        Dye=DEF.Get_Dye();
        yg=DEF.Get_yg();

        DN_N_ints    =DEF.Get_DG21_G21();
        Drho_rho_ints=DEF.Get_DG31_G31();

        // just to make sure this was not making a difference...
        if(fabs(T0*(1.0+zn)/Tz-1.0)>1.0e-14)
            wait_f_r(" General_Solution_info :: please check!!");

        //================================================================================
        // check for nan and inf
        //================================================================================
        if(isinf(DN_N_ints) || isnan(DN_N_ints))
            throw_error("General_Solution_info", "code crashed nan/inf", 2);
    }

    //==============================================================================================
    void show_DlnN_Dlnrho_Tg()
    {
        cout << scientific
             << " DN/N= " << DN_N_ints
             << " Drho/rho= " << Drho_rho_ints << " (both from int x^k Dn dx) "
             << " Tg= " << Tg << endl;
    }

};

//==================================================================================================
// initialization of frequency grid, memory and PDE variables
//==================================================================================================
#include "./Solve_PDE_Plugins/Solve_PDE_initialization.cpp"
//#include "./Solve_PDE_Plugins/Solve_PDE_Xi.cpp"

//==================================================================================================
// for xmgrace output
//==================================================================================================
#ifdef GRACE_DEFINED
#include "./Solve_PDE_Plugins/Solve_PDE_Grace.cpp"
#endif

//==================================================================================================
// Solve simple coupled equation for total energetics of problem
//==================================================================================================
#include "./Solve_PDE_Plugins/Solve_PDE_energetics.cpp"

//==================================================================================================
// late evolution
//==================================================================================================
#include "./Solve_PDE_Plugins/Solve_PDE_late_evolution.cpp"

//==================================================================================================
//
// to output methods for solution, Green's function, approximiations and special functions
//
//==================================================================================================
// most important functions: output_solution, output_Greens, output_Greens_nu
//                           output_fz_functions, output_solution_with_analytics
//--------------------------------------------------------------------------------------------------
#include "./Solve_PDE_Plugins/Solve_PDE_outputs.cpp"

//==================================================================================================
//
// control of stepper variables (step-size, order of scheme etc)
//
//==================================================================================================
#include "./Solve_PDE_Plugins/Solve_PDE_stepper_controls.cpp"

//==================================================================================================
//
// to compute solution for spectrum
//
//==================================================================================================
void fcn_jac_PDE(int *neq, double *z, double *y, double *f, int col, void *p)
{
    ODE_PDE_info *d=(ODE_PDE_info *)p;

    int nx=d->Sol_D.nx;      // number of frequency points

    // copy spectrum to local structures
    for(int k=0; k<nx; k++) d->Sol_D.yarr[k]=y[k];

    // old system setup
    int ind_Te=nx;
    double Drho=y[ind_Te];
    double XHI  =(ind_Te+1<*neq ? y[ind_Te+1] : -1.0);
    double XHeI =(ind_Te+1<*neq ? y[ind_Te+2] : -1.0);
    double XHeII=(ind_Te+1<*neq ? y[ind_Te+3] : -1.0);

    //    if(d->V->runflags.use_Xi_solutions)
    //    {
    //        XHI=SSI_Xi.Get_DXHI(*z)+d->V->cosm->X1s(*z);
    //        XHeI=SSI_Xi.Get_DXHeI(*z)+d->V->cosm->XHeI1s(*z);
    //        XHeII=SSI_Xi.Get_DXHeII(*z)+d->V->cosm->XHeII1s(*z);
    //
    //        //cout << *z << " " << XHI << " " << XHeI << " " << XHeII << endl;
    //        include_level_departure_on();
    //        include_departure_BB_on();
    //    }

    PDE_CODE_def(*neq, *z, d->Sol_D.xarr, d->Sol_D.yarr, Drho, XHI, XHeI, XHeII, d->V, f, col);

    //    include_level_departure_off();
    //    include_departure_BB_off();

    return;
}

//==================================================================================================
//
// call solver to get solutions at different redshifts
//
//--------------------------------------------------------------------------------------------------
// Heating modes are set using 'inputs_SPDE.def_PDE_vars.heating_mode'
//--------------------------------------------------------------------------------------------------
//
//    heating_mode==0: no extra heating;
//    heating_mode==1: DM annihilation;
//    heating_mode==2: decaying particles;
//    heating_mode==3: quasi-instantaneous injection
//    heating_mode==4: damping of acoustic waves;
//    heating_mode==5: tabulated energy injection history
//    heating_mode==6: const mu=1.4 Drho/rho at zi
//    heating_mode==7: delta-function energy release to determine Greens-function
//    heating_mode==8: open mode at this point
//    heating_mode==9: photon injection Greens function with initial setting
//
//==================================================================================================
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inp_SPDE,
                                  Cosmos &cosm,
                                  vector<double> &results)
{
    //==============================================================================================
    // locally used variables (for conveniences)
    //==============================================================================================
    initial_def_PDE_vars inp_dPDE=inp_SPDE.def_PDE_vars;
    Solver_Run_parameters RP=inp_SPDE.RP; // use copy of initial Solver run parameters
    
    int hmode=inp_dPDE.heating_mode;
    double zs=inp_SPDE.zs, ze=inp_SPDE.ze;
    
    // copy input data to structures in defPDE
    inputs_def_PDE startup;
    startup.initial=inp_dPDE;
    
    //==============================================================================================
    // special function outputs if wanted...
    //==============================================================================================
    //string pa=inp_SPDE.path, add=".dat";
    //output_special_functions(cosm, pa, add);  // [JC: defined in "./Solve_PDE_outputs.cpp"]
    //output_t_stim("./", cosm);                // stimulated decay lifetime relation [JC]

    //==============================================================================================
    // restart general runtime variables
    //==============================================================================================
    int nODE=1+(inp_dPDE.evolve_Xe ? 3 : 0);    // add three equations [HI, HeI and HeII]
    if(nODE>1) RP.do_XH_XHe=1;
    
    //==============================================================================================
    // control of output
    //==============================================================================================
    File_outputs outputs;
    if(inp_SPDE.write_outputs==0) outputs.save_final_spec=0;
    if(inp_SPDE.write_outputs>=1) outputs.save_final_spec=1;
    if(inp_SPDE.write_outputs>=2) outputs.save_temp_sol=1;
    if(inp_SPDE.write_outputs>=3) outputs.save_Xi_Drho_sol=1;
    if(inp_SPDE.write_outputs> 3) outputs.save_rest=1;

    if(inp_dPDE.evolve_Xe) outputs.save_Xe_etc=1;
    if(inp_dPDE.include_Lyc_absorption) outputs.save_Lyc_info=1;

    //==============================================================================================
	// output for Grace
    //==============================================================================================
    bool output_spec=inp_SPDE.Grace_file_save;  // output spectrum to file (folder ./temp/Sol/)
    int output_step_spec=1;                     // defines steps between outputs to limit file number
    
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
    //else if(hmode==8){ exten+="new_mode"; }
    else if(hmode==9){ exten+=".Greens_nu"; }
    else throw_error("Solve_Thermalization_Problem", "this runmode does not exist. Exiting.");

    if(inp_dPDE.include_photon_injection_decay) exten+=".photon_inj";
        
    exten+=".PDE_ODE";
    exten+=inp_SPDE.addname;
    
    //==============================================================================================
	// load dQ/dz/rho from file
    //==============================================================================================
    // pass on interpolation information for external heating function
    //----------------------------------------------------------------------------------------------
    if(hmode==5)
        startup.initial.mem_index_heating=load_energy_injection_history(inp_SPDE.heating_file_name);
    
    if(hmode==6 || hmode==9) RP.solve_g_energetics=0;

    //==============================================================================================
    // Solve for total energetics to set several initial values
    //==============================================================================================
    double Drho_rho=1.0e+300;

    if(RP.solve_g_energetics)
        Drho_rho=Solve_global_energetics(zs, ze, cosm, path, exten, startup, outputs.save_rest, 0);

    //==============================================================================================
    // Setup memory and initial grid, as well as the PDE solver
    //==============================================================================================
    ODE_PDE_info ASD;

    if(hmode!=9) init_PDE_memory_and_grid(ASD.Sol_D, inp_SPDE);
    else init_PDE_memory_and_grid_phot_inj(ASD.Sol_D, inp_SPDE);

    //==============================================================================================
    // Setup initial variables for PDE setup routines + set the initial spectrum.
    // The initial spectrum depends on the chosen runmode (pass on through ASD.V).
    //==============================================================================================
    ASD.V.init(zs, ze, ASD.Sol_D.xarr[0], cosm, startup, Drho_rho, 0, 1);
    initialze_x_vars(ASD.Sol_D.xarr, ASD.V, 1);
    initialze_distortion(ASD.V, ASD.Sol_D.xarr, ASD.Sol_D.yarr);

    //==============================================================================================
    // to access all initial data set for PDE problem (defined in define_PDE.h)
    //==============================================================================================
    inputs_def_PDE settings=ASD.V.inputs;
    write_parameter_info(path, exten, cosm, inp_SPDE, settings);
    
    //==============================================================================================
    // Setup local ODE solver
    //==============================================================================================
    int nx =ASD.Sol_D.nx;
    int neq=nx+nODE;

    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info_PDE;

    init_ODE_Solver(nODE, zs, ASD, Sz, tols);

    ODE_Solver_info_PDE.p=&ASD;
    ODE_Solver_info_PDE.LA_solver="Gaussian";
    //ODE_Solver_info_PDE.LA_solver="BICG";
    //ODE_Solver_info_PDE.LA_solver="Gaussian-GSL";
    //ODE_Solver_info_PDE.check_Jacobian(zs, 1.0e-4);
    //RP.num_jac_PDE=0;
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE, RP.num_jac_PDE);
    
    //==============================================================================================
	// prepare grace output
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE) prepare_Grace(write_JPEG_GRACE, ASD.Sol_D.xarr.back(), settings);
#endif
    
    //==============================================================================================
    // open files for main outputs
    //==============================================================================================
    open_files_SPDE(path, exten, outputs);

    //==============================================================================================
    // output simple redshift dependent functions
    //==============================================================================================
    if(outputs.save_rest) output_fz_functions(outputs.f_z_file, zs, ze, cosm, ASD.V);

    //==============================================================================================
    // store information relevant to outputs
    //==============================================================================================
    General_Solution_info Sol_info_z(cosm.TCMB(0));
    Sol_info_z.update(zs, ASD.V);

    //----------------------------------------------------------------------------------------------
    // compute mu(x==10)
    //----------------------------------------------------------------------------------------------
    double mu_x10=compute_mu(ASD.Sol_D.x10(), ASD.Sol_D.y10(), Sol_info_z.Tg, Sol_info_z.Te);

    // use estimated value of mu0 instead of == 0
    if(hmode==3 || hmode==7){ mu_x10=1.401*Drho_rho; cout << " estimated mu== " << mu_x10 << endl; }

    //==============================================================================================
    // output initial condition
    //==============================================================================================
    if(output_spec) output_solution(RP.output_count++, path, exten, Sol_info_z, ASD);

    //==============================================================================================
	// save initial temperatures and temperature difference
    //==============================================================================================
    Temperature_Shift_Data TSD(zs, ASD.V);

    cout << " Entering PDE run. " << endl;
    
    //==============================================================================================
    // arrays for atomic transition spectrum
    //==============================================================================================
    vector<double> xat_arr, Dn_atomic, Dn_atomic_S;
    int nptsx=settings.initial.nptsx;
    Evolve_Atomic_line_spectrum_Solver_Info Dn1_Solver_Data(nptsx, ASD.Sol_D.xarr[0], ASD.Sol_D.xarr.back());

//    //==============================================================================================
//    // setup for independent Xi solution
//    //==============================================================================================
//    dODE_Xi.init(cosm, zs, inp_dPDE.include_collisions, inp_dPDE.include_Lyc_absorption);
//    SSI_PDE.update_Solution_Info(zs, Sz.y[nx], ASD.V.Get_Tg(), 0, 0, 0);
//    vars_PDE_def RTVars_II=ASD.V;
//    RTVars_II.runflags.use_Xi_solutions=1; // use the precomputed solutions here
    ODE_solver_Solution Sz_II=Sz;
//    ODE_Solver_data ODE_Solver_info_PDE_II;
//    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE_II, fcn_jac_PDE, RP.num_jac_PDE);

    //==============================================================================================
    // output to grace (JPEG)
    //==============================================================================================
#ifdef GRACE_DEFINED
    if (!(RP.output_count%GR_output_step) && output_GRACE && GraceIsOpen())
        
        output_Grace(zs, write_JPEG_GRACE, ASD.V,
                     ASD.Sol_D.xarr, Sz.y, Sz_II.y,
                     ASD.Sol_D.xarr, Sz.y, Sz.y,
                     exten, RP.output_count, hmode, path);
#endif
    
    //==============================================================================================
    //
	// the main run
    //
    //==============================================================================================
    Step_Size_Data SSD(zs, ze);

    do
    {
        //================================================================================
        // check if the difference between Te and Tg becomes large. If so, shift to new
        // reference blackbody and restart calculation
        //================================================================================
        check_temperature_shift(SSD, ASD.Sol_D, RP, ASD.V, TSD, Sz, tols, ODE_Solver_info_PDE);

        //================================================================================
        // find optimal dz. This depends on runmodes, so please check function
        //================================================================================
        SSD.set_dz_z_curr(ASD.Sol_D, ASD.V, RP, TSD, settings);
        //SSD.set_dz_z_curr_yparameter(cosm, ASD.V.Get_ye());
        
        //================================================================================
        // control of redshift variables
        //================================================================================
        SSD.set_time_fac(ASD.V, ASD.Sol_D.xarr, cosm, Sz, tols, ODE_Solver_info_PDE);
        
        //--------------------------------------------------------------------------------
        // control overshooting [no overshooting for zcrit == zout]
        //--------------------------------------------------------------------------------
        SSD.Set_zcrit_ODE(inp_dPDE, RP);

        //================================================================================
        // set redshift variables
        //================================================================================
        SSD.update_Solver_Timestep();

        if(RP.show_messages>=2) SSD.show();

        if(RP.show_messages>=1) Sol_info_z.show_DlnN_Dlnrho_Tg();
        
        //--------------------------------------------------------------------------------
        // maximal order of implicit scheme [usually 6 but depends on mode]
        //--------------------------------------------------------------------------------
        int maxorder=Set_maxorder_ODE(SSD.zin, inp_dPDE);

        //================================================================================
        //
        // do time-step. This really is where all the action is happening
        //
        //================================================================================
        if(SSD.zin>=inp_SPDE.zlate)
            ODE_Solver_Solve_history_PDE_ODE_OAE(SSD.zin, SSD.zout, SSD.zcrit,
                                                 SSD.Dzmin, SSD.Dzmax, Sz,
                                                 ODE_Solver_info_PDE, nODE, 0, maxorder);

        else Solve_History_late(SSD.zin, SSD.zout, SSD.Dzmin, SSD.Dzmax, ASD.Sol_D.xarr, ASD.V, Sz);

        //================================================================================
        // approximate update for ye-parameter & Gi integrals
        //================================================================================
        fcn_jac_PDE(&neq, &SSD.zout, &Sz.y[0], &Sz.dy[0], -1, ODE_Solver_info_PDE.p);
        ASD.V.update_ye(SSD.zout, SSD.dz);
        ASD.V.update_DGi_Integrals(ASD.Sol_D.xarr, Sz.y);
        Sol_info_z.update(SSD.zout, ASD.V);

//        //================================================================================
//        // solve independent Xi
//        //================================================================================
//        SSI_PDE.update_Solution_Info(zout, Sz.y[nx], ASD.V.Get_Tg(),
//                                     ASD.V.Get_dXHI1s_dz_phot(),
//                                     ASD.V.Get_dXHeI1s_dz_phot(),
//                                     ASD.V.Get_dXHeII1s_dz_phot());
//
//        //evolve_Xi(zin, zout, outputs.DXi_file);
//        evolve_Xi_Recfast(zin, zout, outputs.DXi_file);
//
//        Set_vars_PDE_def(RTVars_II);
//        // advance solution
//        ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, zcrit, Dzl, Dzm, Sz_II,
//                                             ODE_Solver_info_PDE_II, nODE, 0, maxorder);
//
//        // approximate update for ye-parameter & Gi integrals
//        ASD.V.update_ye(zout, dz);
//        ASD.V.update_DGi_Integrals(ASD.Sol_D.xarr, Sz_II.y);
//
//        //================================================================================
//        // return to the usual run settings
//        //================================================================================

        //================================================================================
        if(RP.show_messages>=3)

            show_message_temperature_shift(zs, SSD.zout, nx, RP, ASD.V, TSD, Sol_info_z, Sz);

        //================================================================================
        // some general info from run
        //================================================================================
        if(RP.show_messages>=1)
        {
            cout << "\n ====================================================="
                 << "===================================================== \n" << endl;
            
            cout << " z= " << SSD.zout
                 << " DG21_G21= " << Sol_info_z.DN_N_ints
                 << " DG31_G31= " << Sol_info_z.Drho_rho_ints
                 << " xinj= " << settings.initial.xinj
                 << " x_dec= " << settings.initial.x_dec << endl;

            cout << " DT_Tg_shift= " << ASD.V.Get_DT_Tg_shift_tot()
                 << " DTg_Tz_in= " << ASD.V.Get_DTg_Tz_i()
                 << " DTg_N_Tz_in= " << ASD.V.Get_DTg_N_Tz_i()
                 << " DN_N_i= " << settings.initial.DN_N_inj << endl;
            
            cout << "\n ====================================================="
                 << "===================================================== " << endl;
        }
        
        if(RP.show_messages>=5) wait_f_r();
        
        //================================================================================
        // write results (for all output times)
        //================================================================================
        if(outputs.save_temp_sol)
        {
            output_temperature_solution(outputs.Te_file, Sol_info_z, ASD.V);
            output_ye_solution(outputs.ye_file, Sol_info_z);
        }

        if(outputs.save_Xi_Drho_sol)
        {
            output_rho_solution(outputs.rho_file, SSD.zout, ASD.V);
            output_Xi_solution(outputs.Xi_file, SSD.zout, ASD.V);
        }
        
        //================================================================================
        // write spectral distortion
        //================================================================================
        if(output_spec && !(RP.output_count%output_step_spec))
        {
            output_solution(RP.output_count, path, exten, Sol_info_z, ASD);
            
            output_solution_with_analytics(RP.output_count, path, exten, Sol_info_z, ASD);
        }

        //================================================================================
        // compute atomic source term and write output to file
        //================================================================================
        if(inp_dPDE.include_Atomic_Source_term) // && zin<1.0e+6 && zin>700.0)
        {
            Evolve_Atomic_line_spectrum(SSD.zout, Sol_info_z.Te, Sol_info_z.Tg,
                                        ASD.Sol_D.xarr, Sz.y, cosm,
                                        inp_dPDE.nShells, inp_dPDE.bb_trans, inp_dPDE.fb_trans,
                                        Dn1_Solver_Data, xat_arr, Dn_atomic, Dn_atomic_S);
        }

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(RP.output_count%GR_output_step) && output_GRACE && GraceIsOpen())
            
            output_Grace(SSD.zout, write_JPEG_GRACE, ASD.V,
//                         ASD.Sol_D.xarr, Sz_II.y, Sz.y,
                         ASD.Sol_D.xarr, Sz.y, Sz_II.y,
                         xat_arr, Dn_atomic, Dn_atomic_S,
                         exten, RP.output_count, hmode, path);
#endif
        
        RP.output_count++;
        
        if(RP.show_messages>=2) cout << endl;

        //================================================================================
        // output extra equations solution
        //================================================================================
        if(outputs.save_Xe_etc)

            output_Xi_solution_full(outputs.Xe_file, Sol_info_z, RP, ASD.V, Sz, nx);

        //================================================================================
        // output info about lyc
        //================================================================================
        if(outputs.save_Lyc_info)

            output_Lyc_info(outputs.Lyc_file, SSD.zout, ASD.V, Sz);

        //================================================================================
        // update redshift for next step
        //================================================================================
        SSD.zin=SSD.zout;
    }
    while(SSD.zout>SSD.ze);
    
    //==============================================================================================
	// do last output
    //==============================================================================================
    Sol_info_z.update(SSD.zout, ASD.V);

    if(outputs.save_final_spec)
    {
        string info=create_parameter_info(settings, cosm.Get_T_CMB0());
        output_solution(outputs.Dn_file, info, Sol_info_z, ASD);
    }

    //==============================================================================================
    if(hmode==7) output_Greens(path, exten, zs, settings.initial.z_h,
                               Sol_info_z, ASD.V,
                               ASD.V.Get_Tg_eff_rho(),
                               ASD.V.Get_Tg_eff_N(),
                               // distortion visibility function
                               //Sol_info_z.Drho_rho_ints/Drho_rho,
                               ASD.V.Get_Drho_rho_d()/Drho_rho,
                               ASD.Sol_D.xarr, Sz.y);

    //==============================================================================================
    if(hmode==9)
    {
        double x0=settings.initial.xinj;
        output_Greens_nu(path, exten, zs, x0,
                         Sol_info_z, ASD.V,
                         ASD.V.Get_Tg_eff_rho(),
                         ASD.V.Get_Tg_eff_N(),
                         // distortion visibility function
                         //Sol_info_z.Drho_rho_ints/Drho_rho,
                         ASD.V.Get_Drho_rho_d()/Drho_rho,
                         Drho_rho,
                         ASD.Sol_D.xarr, Sz.y);

        double DN_N_shift    =3.0*ASD.V.Get_DT_Tg_shift_tot();
        double DN_N_f        =DN_N_shift+Sol_info_z.DN_N_ints;
        
        double Drho_rho_shift=4.0*ASD.V.Get_DT_Tg_shift_tot();
        double Drho_rho_f    =Drho_rho_shift+Sol_info_z.Drho_rho_ints;
        
        cout << "\n ====================================================="
             << "===================================================== \n" << endl;

        cout << " z = " << zs << " --> " << SSD.zout << endl;
        cout << " DN_N_shift= " << DN_N_shift << " DN_N_f " << DN_N_f
             << " J_N= " << DN_N_f/settings.initial.DN_N_inj << endl;
        cout << " Drho_rho_shift= " << Drho_rho_shift << " Drho_rho_f " << Drho_rho_f
             << " J_rho_tot= " << Drho_rho_f/Drho_rho
             << " J_dist = " << ASD.V.Get_Drho_rho_d()/settings.derived.Drho_rho_inj << endl;
        
        cout << " DG21_G21= " << Sol_info_z.DN_N_ints
             << " DG31_G31= " << Sol_info_z.Drho_rho_ints << endl;
        cout << " DT_Tg_shift= " << ASD.V.Get_DT_Tg_shift_tot()
             << " DTg_Tz_in= " << ASD.V.Get_DTg_Tz_i()
             << " DN_N_i= " << settings.initial.DN_N_inj
             << " Drho_rho_i= " << settings.derived.Drho_rho_inj << endl;

        cout << "\n ====================================================="
             << "===================================================== " << endl;
    }

    //==============================================================================================
    // pass back visibility info
    //==============================================================================================
    double Jfunc=compute_mu(ASD.Sol_D.x10(), ASD.Sol_D.y10(), Sol_info_z.Tg, Sol_info_z.Te)/mu_x10;
    results.push_back(Jfunc);

    if(hmode==2 || 6)
    {
        results.push_back(ASD.V.Get_Drho_rho_d()/settings.derived.Drho_rho_inj);
    }

    if(hmode==9)
    {
        double DN_N_f    =3.0*ASD.V.Get_DT_Tg_shift_tot()+Sol_info_z.DN_N_ints;
        double Drho_rho_f=4.0*ASD.V.Get_DT_Tg_shift_tot()+Sol_info_z.Drho_rho_ints;

        results.push_back(DN_N_f/settings.initial.DN_N_inj);
        results.push_back(Drho_rho_f/settings.derived.Drho_rho_inj);
        results.push_back(ASD.V.Get_Drho_rho_d()/settings.derived.Drho_rho_inj);
        results.push_back((Drho_rho_f-(4.0/3.0)*DN_N_f)/settings.derived.Drho_rho_inj);
    }

    //==============================================================================================
	// Flush the output buffer and close Grace 
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE && GraceIsOpen())
    {
        if(RP.show_messages>=0) wait_f_r(" reached final redshift ");
        GraceClose();
    }
#endif
    
    close_files_SPDE(outputs);
    
    //==============================================================================================
	// reset global pointers
    //==============================================================================================
    ODE_Solver_info_PDE.clear();

    return;
}

//==================================================================================================
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inp_SPDE, Cosmos &cosm)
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
void Solve_Thermalization_Problem_CKS(const inputs_Solve_PDE &inp_SPDE,
                                      Cosmos &cosm,
                                      string source_file)
{ return; }

//#include "./Solve_PDE_Plugins/Solve_PDE_CKS.cpp"

//==================================================================================================
//==================================================================================================
