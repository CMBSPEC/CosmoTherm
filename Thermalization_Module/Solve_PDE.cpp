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
// Temperature conventions for thermalization (see also runfiles/Runfile_Guide.md).
// Tz = TCMB = T0*(1+z). Tg = T_ref sets x = h nu/(k Tg) and the stored distortion.
// In CS2012 and DCpack the grid reference is called Tz. Pass CosmoTherm's Tg in that role.
// Tg_N = Get_Tg_eff_N() is the temperature of a blackbody with the current photon number.
// A reset sets Tg to Tg_N. Between resets they can differ, even for a pure blackbody.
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
#include "CosmoTherm.h"
#include "routines.h"
#include "Cosmos.h"
#include "ODE_solver.h"
#include "PDE_solver.h"
#include "CSpack.h"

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

//JDMOD: Added 21cm signal modelling
#include "parameters_21cm_modelling.h"
#include "solution_21cm_modelling.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;
using namespace ODE_solver;

void fcn_jac_PDE(int *neq, double *z, double *y, double *f, int col, void *p);

//==================================================================================================
//
// Structures that are used by ODE setup routines
//
//==================================================================================================
struct ODE_PDE_info
{
    string mode;
    double mu_x10;   // initial value of mu(x=10)
    int PDE_half_bandwidth; // 0 for full columns
    vars_PDE_def V;
    Solver_data_setup SD;
    void (*fcn)(int *neq, double *z, double *y, double *f, int col, void *p);

    ODE_PDE_info()
    {
        fcn=NULL;
        PDE_half_bandwidth=0;
        mode="PDE"; // Available modes:
                    // "PDE"      : PDE setup with Kompaneets equation
                    // "PDE-corr" : PDE setup with iterative exact kernel correction
                    // "exact"    : exact CSpack scattering kernel
                    // "exact-Msc": exact CSpack scattering kernel with interpolation over Te and Tg
                    // "SS_C"     : SS_C  CSpack scattering kernel (not working for general cases)
    }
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

    void init(double T0)
    {
        this->T0=T0;
        ye=yg=Dye=0.0;
    }

    General_Solution_info() { this->init(2.7255); };
    General_Solution_info(double T0)
    {
        this->init(T0);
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
        if(std::isinf(DN_N_ints) || std::isnan(DN_N_ints))
            throw_error("General_Solution_info", "code crashed nan/inf", 2);
    }

    //==============================================================================================
    void show_DlnN_Dlnrho_Tg(string mode)
    {
        cout << scientific
             << " DN/N= " << DN_N_ints
             << " Drho/rho= " << Drho_rho_ints << " (both from int x^k Dn dx) "
             << " Tg= " << Tg << " (" << mode << ")" << endl << endl;
    }

};

//==================================================================================================
// updating the distortion solution for return
//==================================================================================================
void Results_Data::update_Results(const vars_PDE_def &V, double T0)
{
    nu=V.x; DI=V.Dnx; // just to copy the vectors
    
    double Tg_Tz=V.Get_Tg_Tz();   // factor between Tref and TCMB
    double Tg0=T0*Tg_Tz;          // this is the temperature Tg at z=0
    double fac=2.0*const_h/const_cl/const_cl/pow(const_h_kb/Tg0, 3)*1.0e+23; // ~ 2.701e+8
    
    // convert into proper units
    for(int ix=0; ix<(int)nu.size(); ix++)
    {
        nu[ix]=V.x[ix]/(const_h_kb/Tg0)/1.0e+9; // in GHz
        
        double Dnlp_x=-temperature_shift(V.x[ix], Tg_Tz-1.0); // == npl[(x)]-npl[x*(1+DT_T)]
        
        DI[ix]=fac*pow(V.x[ix], 3)*(V.Dnx[ix]+Dnlp_x);
    }
    
    return;
}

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
//
// control of stepper variables (step-size, order of scheme etc)
//
//==================================================================================================
#include "./Solve_PDE_Plugins/Solve_PDE_stepper_controls.cpp"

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
void fcn_jac_PDE(int *neq, double *z, double *y, double *f, int col, void *p)
{
    ODE_PDE_info &d=*(ODE_PDE_info *)p;

    // Photon columns share the same trial spectrum.
    if(!d.PDE_half_bandwidth || col<=0 || col>=d.V.nx) d.V.update_Solution(*z, y);

    //    if(d.V->runflags.use_Xi_solutions)
    //    {
    //        XHI=SSI_Xi.Get_DXHI(*z)+d.V->cosm->X1s(*z);
    //        XHeI=SSI_Xi.Get_DXHeI(*z)+d.V->cosm->XHeI1s(*z);
    //        XHeII=SSI_Xi.Get_DXHeII(*z)+d.V->cosm->XHeII1s(*z);
    //
    //        //cout << *z << " " << XHI << " " << XHeI << " " << XHeII << endl;
    //        include_level_departure_on();
    //        include_departure_BB_on();
    //    }

    //PDE_CODE_def(*neq, *z, d.V, f, col);

    if(d.mode!="PDE-corr") PDE_CODE_def(*neq, *z, d.V, d.SD, f, col, d.mode, d.PDE_half_bandwidth);

//    // attempt to set up perturbative treatment. It is not working...
//    else
//    {
//        if(col>=0) PDE_CODE_def(*neq, *z, d.V, d.SD, f, col, "PDE");
//        else
//        {
//            vector<double> f2(*neq);
//            PDE_CODE_def(*neq, *z, d.V, d.SD, &f2[0], -1, "PDE");
//            PDE_CODE_def(*neq, *z, d.V, d.SD,  f    , -1, "exact");
//
//            if(col==-1){ f[0]=f2[0]; f[*neq-1-d.V.nODE]=f2[*neq-1-d.V.nODE]; }
//            else
//            {
//                // evaluate f(y)-f0(y)
//                for(int i=0; i<*neq; i++) f[i]-=f2[i];
//                f[0]=f[*neq-1-d.V.nODE]=0.0;
//                f[*neq-1]=0.0;
//            }
//
//            // make sure to overwrite algebraic boundary equations
//            f[0]=f2[0]; f[*neq-1-d.V.nODE]=f2[*neq-1-d.V.nODE];
//        }
//    }

    //    include_level_departure_off();
    //    include_departure_BB_off();

    //*z=(0.05/4.55e-10); // conver to redshift
    //output_Jacobian(*z, *neq, y, d);

    return;
}

//==================================================================================================
//
// all runtime data required to perform calculation
//
//==================================================================================================
struct All_Runtime_Data
{
    int clearstep;
    double nx_fac;
    int dc_mode=-1;  // Only the DC comparison overrides the runfile's emission mode.
    ODE_PDE_info ASD;

    string output_name() const
    {
        if(dc_mode==0) return ASD.mode+"-DC-BR";
        if(dc_mode==5) return ASD.mode+"-DCpack-BR";
        return ASD.mode;
    }
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_info;
    double clear_jac_The;

    General_Solution_info SI;

    Global21cmSignal Sol21cm;   //JDMOD: Added 21cm sol

    All_Runtime_Data(){ clearstep = 1; nx_fac=1.0; clear_jac_The=-1.0; };

    void initialize_all(double Drho_rho, int hmode,
                        const inputs_def_PDE &startup,
                        inputs_Solve_PDE inp,
                        Cosmos &cosm);

    void advance_solution(const Solver_Run_parameters &RP,
                          const inputs_Solve_PDE &inp_SPDE,
                          const Step_Size_Data &SSD,
                          const Temperature_Shift_Data &TSD);

    void Solution_update(const Step_Size_Data &SSD)
    {
        double z=SSD.zout;
        ASD.fcn(&ASD.V.neq, &z, &Sz.y[0], &Sz.dy[0], -1, ODE_info.p);

        ASD.V.update_ye(SSD.zout, SSD.dz);
        ASD.V.update_DGi_Integrals();
        ASD.V.update_Grace_info();

        SI.update(SSD.zout, ASD.V);

        //JDMOD: This is where the main call for 21cm modelling happens
        if(get_21cm_parameters().model_21cm)
            Sol21cm.advance_solution(SSD.zout, ASD.V);
    }

    void check_clear_Jacobian(double zs, double z, double The, bool show=0)
    {
        // no need to reset full jacobian
        if(ODE_info.do_check_nonzero_ODE==0) return;

        // when Te'>Te --> the matrix becomes more dense. Hence clearing is more important
        // in this case. When the matrix becomes more sparse, some time is wasted but that
        // is more acceptable, hence less frequent clearing is required.
        double clear_fac_down=3.0, clear_fac_up=1.1;

        if(clear_jac_The==-1.0) clear_jac_The=The;
        else if(ASD.mode.compare(0, 3, "PDE")!=0)
        {
            if(clear_fac_up*clear_jac_The<=The || clear_jac_The/clear_fac_down>=The)
            {
                clear_jac_The=The;
                ODE_info.clear_Jacobian();
                if(show) cout << " Clearing Jacobian at z= " << z << " (mode: '"<< ASD.mode << "')" << endl;
            }
            else if((1.0+z)<=(1.0+zs)/pow(clear_fac_down, clearstep))
            {
                ODE_info.clear_Jacobian();
                clearstep++;
                if(show) cout << " Clearing Jacobian at z= " << z << " (mode: '"<< ASD.mode << "')" << endl;
            }
        }
    }
};

//==================================================================================================
void All_Runtime_Data::initialize_all(double Drho_rho, int hmode,
                                      const inputs_def_PDE &startup,
                                      inputs_Solve_PDE inp,
                                      Cosmos &cosm)
{
    //==============================================================================================
    // directly modify some of the runflags here. This can in principle be made into some
    // controllable parameters if of interest. [added March 2023, JC]
    //==============================================================================================
    //ASD.V.runflags.switch_off_soft_photon_heating();
    //ASD.V.runflags.switch_off_ff_heating();

    //==============================================================================================
    double zs=inp.zs, ze=inp.ze;

    ASD.V.nODE=1+(startup.initial.evolve_Xe ? 3 : 0); // add three equations [HI, HeI and HeII]
    // T_N, optionally T_C, and the net soft energy for the compensating Y source.
    if(startup.initial.emission_mode==5)
        ASD.V.nOAE=1+startup.initial.DCpack_uses_TC()+startup.initial.DCpack_emissivity_Y();
    else ASD.V.nOAE=!startup.initial.solve_Idc_integral;

    inp.npts*=nx_fac;                                 // increase number of points by some factor
                                                      // (e.g., PDE needs more points than kernel)
    //==============================================================================================
    // Setup memory and initial grid, as well as the ODE solver
    //==============================================================================================
    if(ASD.mode.compare(0, 3, "PDE")==0)
    {
        ASD.fcn=fcn_jac_PDE;

        if(ASD.mode=="PDE-non-linear") ASD.V.runflags.add_nonlinear_terms=1;

        if(hmode!=7) init_PDE_memory_and_grid(ASD.V, inp, inp.RP.show_messages);
        else init_PDE_memory_and_grid_phot_inj(ASD.V, inp, inp.RP.show_messages);
        //init_PDE_memory_and_grid_log(ASD.V, inp, inp.RP.show_messages);

        // prepare for correction function call when requested
        if(ASD.mode=="PDE-corr")
        {
            ODE_info.max_it=1;
            ASD.SD.init(ASD.V.x, "exact", "CSpack");
        }

        // One-sided stencils reach four bins at the edges.
        if(!inp.RP.num_jac_PDE && (ASD.mode=="PDE" || ASD.mode=="PDE-non-linear"))
            ODE_info.PDE_half_bandwidth=ASD.PDE_half_bandwidth=4;

        ODE_info.LA_solver="Gaussian";
        //ODE_info.do_check_nonzero_ODE=1;
    }
    else if(ASD.mode.compare(0, 5, "exact")==0 || ASD.mode=="SS_C")
    {
        ASD.fcn=fcn_jac_PDE;

        if(hmode!=7) init_PDE_memory_and_grid_log(ASD.V, inp, inp.RP.show_messages);
        else init_PDE_memory_and_grid_phot_inj(ASD.V, inp, 1, inp.RP.show_messages);

        ASD.SD.init(ASD.V.x, ASD.mode, "CSpack");

        // no need to exclude buffer area
        ASD.V.runflags.buf=0;
        ASD.V.runflags.include_rel_corrs=1;

        //ODE_info.LA_solver="Gaussian";
        ODE_info.LA_solver="BICG";
        //ODE_info.LA_solver="Gaussian-GSL";
        // The DC temperature columns can vanish initially and become nonzero during evolution.
        ODE_info.do_check_nonzero_ODE=(startup.initial.emission_mode!=5);
    }
    else throw_error("initialize_all", "no valid mode chosen", 3);

    //==============================================================================================
    // Setup initial variables for PDE setup routines + set the initial spectrum.
    // The initial spectrum depends on the chosen runmode (pass on through ASD.V).
    //==============================================================================================
    ASD.V.neq=ASD.V.nx+ASD.V.nODE+ASD.V.nOAE;
    bool show_mess = (inp.RP.show_messages>=1 ? true : false);
    ASD.V.init(zs, ze, cosm, startup, Drho_rho, show_mess);
    ASD.V.initialize_x_vars(ASD.mode, show_mess);
    ASD.V.initialize_distortion();
    ASD.SD.prepare_Msc(cosm.ThetaCMB(ze), cosm.ThetaCMB(zs), ASD.V.Int_w);

    //==============================================================================================
    // Setup local ODE solver
    //==============================================================================================
    init_ODE_Solver(zs, ASD.V, Sz, tols);

    ODE_info.p=&ASD;
    //ODE_info.check_Jacobian(zs, 1.0e-4);
    //RP.num_jac_PDE=0;

    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_info, ASD.fcn, inp.RP.num_jac_PDE);

    //==============================================================================================
    // other parts of solver info
    //==============================================================================================
    SI.init(cosm.TCMB(0));
    SI.update(zs, ASD.V);
    ASD.V.update_DGi_Integrals(); // JC: info for Grace when initial distortion is present
    ASD.V.update_Grace_info();
    
    //----------------------------------------------------------------------------------------------
    // compute mu(x==10)
    //----------------------------------------------------------------------------------------------
    ASD.mu_x10=compute_mu(ASD.V.x10(), ASD.V.Dnx10(), SI.Tg, SI.Te);

    // use estimated value of mu0 instead of == 0
    if(hmode==3)
    {
        ASD.mu_x10=1.401*Drho_rho;
        cout << " estimated mu== " << ASD.mu_x10 << endl;
    }

    if(get_21cm_parameters().model_21cm) Sol21cm.init(cosm); //JDMOD: Initializing 21cm sol

    return;
}

//==================================================================================================
void All_Runtime_Data::advance_solution(const Solver_Run_parameters &RP,
                                        const inputs_Solve_PDE &inp_SPDE,
                                        const Step_Size_Data &SSD,
                                        const Temperature_Shift_Data &TSD)
{
    //================================================================================
    // simplify access to data
    //================================================================================
    inputs_def_PDE settings=ASD.V.inputs;
    initial_def_PDE_vars inp_dPDE=settings.initial;
    int nODE_S=ASD.V.nODE+((ASD.mode.compare(0, 5, "exact")==0 || ASD.mode=="SS_C") ? ASD.V.nx : 0);

    //================================================================================
    // Respect the requested maximum and the redshift-dependent stability limit.
    //================================================================================
    const int maxorder=clamp(RP.implicit_solver_order, 1, Set_maxorder_ODE(SSD.zin, inp_dPDE));

    //================================================================================
    //
    // prepare time-step
    //
    //================================================================================
    if(TSD.do_shift) reset_CMB_temperature(RP, ASD, Sz, tols, ODE_info);

    update_errors(SSD.zin, ASD.V, tols, ODE_info);

    //--------------------------------------------------------------------------------
    // clear Jacobian from time to time as it becomes more and more sparse
    //--------------------------------------------------------------------------------
    check_clear_Jacobian(inp_SPDE.zs, SSD.zin, ASD.V.Th_e, RP.show_messages>=0 ? 1:0);

    //================================================================================
    //
    // do time-step. This really is where all the action is happening
    //
    //================================================================================
    ODE_Solver_Solve_history_PDE_ODE_OAE(SSD.zin, SSD.zout, SSD.zcrit,
                                         SSD.Dzmin, SSD.Dzmax, Sz,
                                         ODE_info, nODE_S, ASD.V.nOAE, maxorder);
    
    //================================================================================
    // do approximate update for ye-parameter & Gi integrals
    //================================================================================
    Solution_update(SSD);

    if(RP.show_messages>=2) SI.show_DlnN_Dlnrho_Tg(output_name());

    return;
}

//==================================================================================================
//
// defines various setups for comparative runs
//
//==================================================================================================
#include "./Solve_PDE_Plugins/Solve_PDE_setups.cpp"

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
//    heating_mode==3: quasi-instantaneous injection (Gaussian in cosmic time or redshift)
//    heating_mode==4: damping of acoustic waves;
//    heating_mode==5: tabulated energy injection history
//    heating_mode==6: const mu=1.4 Drho/rho at zi
//    heating_mode==7: photon injection [following C2015]
//    heating_mode==8: soft emission + heating setup
//    heating_mode==9: cosmic string setup
//
//==================================================================================================
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inp_SPDE,
                                  Cosmos &cosm,
                                  vector<Results_Data> &results)
{
    //==============================================================================================
    // locally used variables (for conveniences)
    //==============================================================================================
    initial_def_PDE_vars inp_dPDE=inp_SPDE.def_PDE_vars;
    Solver_Run_parameters RP=inp_SPDE.RP;               // use copy of initial Solver run parameters
    RP.output_headers=1;                                // give sign to write headers to files [JC]
    
    int hmode=inp_dPDE.heating_mode;
    double zs=inp_SPDE.zs, ze=inp_SPDE.ze;

    //----------------------------------------------------------------------------------------------
    // copy input data to structures in defPDE
    //----------------------------------------------------------------------------------------------
    inputs_def_PDE startup;
    startup.initial=inp_dPDE;
    const bool compare_dc=inp_SPDE.setup=="DC_comparison";
    if(compare_dc)
    {
        // Check availability before the common energetics calculation or either solve.
        startup.initial.emission_mode=5;
        const string error=startup.initial.emission_mode_error();
        if(!error.empty()) throw_error("DC_comparison", error, 1);
        startup.initial.emission_mode=0;
    }

    //==============================================================================================
    // special function outputs if wanted...
    //==============================================================================================
    //string pa=inp_SPDE.path, add=".dat";
    //output_special_functions(cosm, pa, add);   // defined in "./Solve_PDE_outputs.cpp" [JC]
    //output_t_stim("./", inp_dPDE, cosm);       // stimulated decay lifetime relation [JC]

    //==============================================================================================
    // control of output
    //==============================================================================================
    File_outputs outputs;
    if(inp_SPDE.write_outputs<=0) outputs.save_final_spec=0;
    if(inp_SPDE.write_outputs>=1) outputs.save_final_spec=1;
    if(inp_SPDE.write_outputs>=2) outputs.save_temp_sol=1;
    if(inp_SPDE.write_outputs>=3) outputs.save_Xi_Drho_sol=1;
    if(inp_SPDE.write_outputs> 3) outputs.save_rest=1;

    //JDMOD: option to supress outputs
    if(inp_SPDE.write_outputs>=1 && inp_dPDE.evolve_Xe) outputs.save_Xe_etc=1;
    if(inp_SPDE.write_outputs>=1 && inp_dPDE.include_Lyc_absorption) outputs.save_Lyc_info=1;
    if(inp_SPDE.write_outputs>=1 && get_21cm_parameters().model_21cm)
    {
        outputs.save_g21cm_info=1;
        outputs.save_spectrum_21cm=1;
    }
    if(inp_SPDE.write_outputs>=1 && hmode==9) outputs.save_CS_etc=1;

    //----------------------------------------------------------------------------------------------
    // extension for filename
    //----------------------------------------------------------------------------------------------
    string path=inp_SPDE.path, exten="";

    if(hmode==0) exten=".no_distortion";
    else if(hmode==0 && inp_dPDE.include_Hubble) exten=".cooling";
    else if(hmode==1) exten+=".annihilation";
    else if(hmode==2) exten+=".decay";
    else if(hmode==3 && inp_dPDE.variable_h=="time") exten+=".delta-t";
    else if(hmode==3 && inp_dPDE.variable_h=="redshift") exten+=".delta-z";
    else if(hmode==4 && inp_dPDE.treatment=="CKS") exten+=".acoustic-CKS";
    else if(hmode==4 && inp_dPDE.treatment=="Hu") exten+=".acoustic-Hu";
    else if(hmode==5) exten+=".loaded";
    else if(hmode==6) exten+=".const_mu";
    else if(hmode==7) exten+=".nu_inj";
    else if(hmode==8){ exten+=".soft_heat"; }
    else if(hmode==9){ exten+=".cosmic_string"; }
    else if(hmode==10){ exten+=".photon_conversion."+inp_dPDE.PCpars_m.con_case; }
    else throw_error("Solve_Thermalization_Problem", "this runmode does not exist. Exiting.");

    if(inp_dPDE.include_photon_injection_decay) exten+=".photon_inj";

    exten+=inp_SPDE.addname;

    outputs.path=path; outputs.exten=exten;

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
	  // load dQ/dz/rho from file
    //==============================================================================================
    // pass on interpolation information for external heating function
    //----------------------------------------------------------------------------------------------
    if(hmode==5)
        startup.initial.mem_index_heating=load_energy_injection_history(inp_SPDE.def_PDE_vars.heating_file_name);

    if(hmode==6 || hmode==7 || hmode==8 || hmode==10) RP.solve_g_energetics=0;

    //==============================================================================================
    // Solve for total energetics to set several initial values
    //==============================================================================================
    double Drho_rho=startup.initial.Drho_rho;

    if(RP.solve_g_energetics)
    {
        if(hmode==2 && Drho_rho!=0.0)
            Drho_rho=Solve_global_energetics_large(zs, ze, cosm, startup, outputs.save_rest, RP.show_messages);
        else
            Drho_rho=Solve_global_energetics(zs, ze, cosm, startup, outputs.save_rest,
                                             path, exten, RP.show_messages);
    }

    //==============================================================================================
    // Request various solutions
    //==============================================================================================
    string print_sel=inp_SPDE.Grace_print_sel;
    bool T_shift=(hmode!=7 && hmode!=8 && hmode!=9 ? 1 : 0);
    if(inp_dPDE.include_photon_injection_decay) T_shift=0;
    if(hmode==10 && !inp_dPDE.PCpars_m.shift_G2) T_shift=0;

    vector<All_Runtime_Data> ARD;

    //----------------------------------------------------------------------------------------------
    // chose setup for the run
    //----------------------------------------------------------------------------------------------
    int nSols=choose_setup(inp_SPDE.setup, ARD, inp_SPDE.solver, print_sel, T_shift);

    //----------------------------------------------------------------------------------------------
    // reference set used for common info of all sets
    //----------------------------------------------------------------------------------------------
    ODE_PDE_info &ASD0=ARD[0].ASD;
    General_Solution_info &SI0=ARD[0].SI;

    //----------------------------------------------------------------------------------------------
    // initialize each case
    //----------------------------------------------------------------------------------------------
    for(auto &run : ARD)
    {
        // Each call stores its own copy. Select the treatment before sizing the ODE system.
        if(compare_dc) startup.initial.emission_mode=run.dc_mode;
        run.initialize_all(Drho_rho, hmode, startup, inp_SPDE, cosm);
    }

    results.resize(nSols); //JDMOD: Resizing Results_Data here

//    //==============================================================================================
//    // arrays for atomic transition spectrum
//    //==============================================================================================
//    vector<double> xat_arr, Dn_atomic, Dn_atomic_S;
//    int nptsx=startup.initial.nptsx;
//    Evolve_Atomic_line_spectrum_Solver_Info Dn1_Solver_Data(nptsx, ASD0.V.x[0], ASD0.V.x.back());

//    //==============================================================================================
//    // setup for independent Xi solution
//    //==============================================================================================
//    dODE_Xi.init(cosm, zs, inp_dPDE.include_collisions, inp_dPDE.include_Lyc_absorption);
//    SSI_PDE.update_Solution_Info(zs, Sz.y[nx], ASD0.V.Get_Tg(), 0, 0, 0);
//    vars_PDE_def RTVars_II=ASD0.V;
//    RTVars_II.runflags.use_Xi_solutions=1; // use the precomputed solutions here
//    ODE_solver_Solution Sz_II=Sz;
//    ODE_Solver_data ODE_info_II;
//    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_info_II, fcn_jac_PDE, RP.num_jac_PDE);

    //==============================================================================================
    // to handle outputs to grace (JPEG)
    //==============================================================================================
    vector<Solution_Data *> all_sets;
    for(int k=0; k<nSols; k++) all_sets.push_back(&ARD[k].ASD.V);

    //==============================================================================================
    // to access all initial data set for PDE problem (defined in define_PDE.h)
    //==============================================================================================
    inputs_def_PDE settings=ASD0.V.inputs;
    if(!compare_dc && inp_SPDE.write_outputs>=0) write_parameter_info(path, exten, cosm, inp_SPDE, settings);
    //JDMOD: option to supress output

    //==============================================================================================
    // open files for main outputs
    //==============================================================================================
    vector<File_outputs> all_outputs(nSols);

    for(int k=0; k<nSols; k++)
    {
        all_outputs[k].save_final_spec=outputs.save_final_spec;
        all_outputs[k].save_temp_sol=outputs.save_temp_sol;
        all_outputs[k].save_Xi_Drho_sol=outputs.save_Xi_Drho_sol;
        all_outputs[k].save_rest=outputs.save_rest;
        all_outputs[k].save_Xe_etc=outputs.save_Xe_etc;
        all_outputs[k].save_Lyc_info=outputs.save_Lyc_info;
        all_outputs[k].save_g21cm_info=outputs.save_g21cm_info;
        all_outputs[k].save_spectrum_21cm=outputs.save_spectrum_21cm;
        all_outputs[k].save_CS_etc=outputs.save_CS_etc;
        all_outputs[k].path=outputs.path;
        all_outputs[k].exten=outputs.exten;

        all_outputs[k].path+=ARD[k].output_name()+"/";
        if(inp_SPDE.write_outputs>=0)
        {
            all_outputs[k].open_files();
            if(compare_dc) write_parameter_info(all_outputs[k].path, exten, cosm, inp_SPDE, ARD[k].ASD.V.inputs);
        }

        //------------------------------------------------------------------------------------------
        // prepare all output info
        //------------------------------------------------------------------------------------------
        ARD[k].ASD.V.update_DGi_Integrals();
        ARD[k].ASD.V.update_Grace_info();

        //------------------------------------------------------------------------------------------
        // output simple redshift dependent functions
        //------------------------------------------------------------------------------------------
        if(all_outputs[k].save_rest)
            output_fz_functions(all_outputs[k].f_z_file, zs, ze, cosm, ARD[k].ASD.V);

        //------------------------------------------------------------------------------------------
        // output initial condition
        //------------------------------------------------------------------------------------------
        if(output_spec)
        {
            output_solution(RP.output_count,
                            all_outputs[k].path,
                            all_outputs[k].exten,
                            ARD[k].SI, ARD[k].ASD.V);
        }

        if(outputs.save_final_spec)
        {
            string info=create_parameter_info(ARD[k].ASD.V.inputs, cosm.Get_T_CMB0());
            output_solution(all_outputs[k].Dn_file_i, info, ARD[k].SI, ARD[k].ASD.V);
        }
    }

    RP.output_count++;

    //==============================================================================================
    // output to grace (JPEG)
    //==============================================================================================
#ifdef GRACE_DEFINED
    if(output_GRACE) prepare_Grace(write_JPEG_GRACE, settings, 1.0e-4, ASD0.V.x.back(), print_sel);

    if(output_GRACE && GraceIsOpen())

        output_Grace(zs, write_JPEG_GRACE, ASD0.V, all_sets,
                     RP.output_count, hmode, path, exten);
#endif

    if(RP.show_messages>=0) cout << endl << " Entering main run. " << endl << endl;

    //==============================================================================================
    //
	// the main run
    //
    //==============================================================================================
    // these settings have to be the same for all solutions
    //----------------------------------------------------------------------------------------------
    Temperature_Shift_Data TSD(zs, ASD0.V);
    Step_Size_Data SSD(zs, ze);

    do
    {
        //================================================================================
        // Check whether to reset Tg to the number-matched temperature. If requested,
        // restart all solutions at the same redshift.
        //================================================================================
        check_temperature_shift(SSD, RP, ASD0.V, TSD);

        //================================================================================
        // find optimal dz. This depends on runmodes, so please check function
        //================================================================================
        SSD.set_dz_z_curr(RP, ASD0.V, TSD, settings);
        
        // small steps initially if requested
        if(RP.do_fine_start && ASD0.V.Get_ye()<=2.0 && SSD.zout>=SSD.zs*0.98)
            SSD.set_dz_z_curr_yparameter(cosm, ASD0.V.Get_ye());

        //================================================================================
        // control of redshift variables
        //================================================================================
        SSD.set_time_fac(ASD0.V);

        //--------------------------------------------------------------------------------
        // set redshift variables
        //--------------------------------------------------------------------------------
        SSD.update_Solver_Timestep();

        //--------------------------------------------------------------------------------
        // control overshooting [no overshooting for zcrit == zout]
        //--------------------------------------------------------------------------------
        if(ASD0.V.Get_ye()<=1.0e-5 && SSD.zout>=1.0e+6) SSD.zcrit=SSD.zout;
        else SSD.Set_zcrit_ODE(ASD0.V, RP);

        if(RP.show_messages>=2) SSD.show();

        //================================================================================
        // main time-step
        //================================================================================
        for(int k=0; k<nSols; k++) ARD[k].advance_solution(RP, inp_SPDE, SSD, TSD);

//        //================================================================================
//        // solve independent Xi
//        //================================================================================
//        SSI_PDE.update_Solution_Info(zout, Sz.y[nx], ASD0.V.Get_Tg(),
//                                     ASD0.V.Get_dXHI1s_dz_phot(),
//                                     ASD0.V.Get_dXHeI1s_dz_phot(),
//                                     ASD0.V.Get_dXHeII1s_dz_phot());
//
//        //evolve_Xi(zin, zout, outputs.DXi_file);
//        evolve_Xi_Recfast(zin, zout, outputs.DXi_file);
//
//        Set_vars_PDE_def(RTVars_II);
//        // advance solution
//        ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, zcrit, Dzl, Dzm, Sz_II,
//                                             ODE_info_II, ASD0.V.nODE, 0, maxorder);
//
//        // approximate update for ye-parameter & Gi integrals
//        ASD0.V.update_ye(zout, dz);
//        ASD0.V.update_DGi_Integrals();
//
//        //================================================================================
//        // compute atomic source term and write output to file
//        //================================================================================
//        if(inp_dPDE.include_Atomic_Source_term) // && zin<1.0e+6 && zin>700.0)
//        {
//            Evolve_Atomic_line_spectrum(SSD.zout, SI.Te, SI.Tg,
//                                        ASD0.V.x, ASD0.V.Dnx, cosm,
//                                        inp_dPDE.nShells, inp_dPDE.bb_trans, inp_dPDE.fb_trans,
//                                        Dn1_Solver_Data, xat_arr, Dn_atomic, Dn_atomic_S);
//        }

        //================================================================================
        // return to the usual run settings
        //================================================================================
        show_stepper_info(zs, SSD, RP, TSD, ASD0, SI0);

        //================================================================================
        // write results
        //================================================================================
        for(int k=0; k<nSols; k++)

            output_all_files(all_outputs[k], output_spec, output_step_spec,
                             ARD[k].ASD.V, SSD, RP, ARD[k].SI,
                             all_outputs[k].path, all_outputs[k].exten);

        //================================================================================
        // JDMOD: Pass on any desired results to history within Results_Data
        //================================================================================
        for(int k=0; k<nSols; k++)
        {
            if(results[k].history.x.empty()) results[k].history.init_xarr(ARD[k].ASD.V.x);
            results[k].history.update_solution(ARD[k].ASD.V);
        }

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(RP.output_count%GR_output_step) && output_GRACE && GraceIsOpen())

            output_Grace(SSD.zout, write_JPEG_GRACE, ASD0.V, all_sets,
                         RP.output_count, hmode, path, exten);
#endif

        //================================================================================
        // update info for next step
        //================================================================================
        RP.output_count++;
        RP.output_headers=0;
        TSD.do_shift=0;
        SSD.zin=SSD.zout;
    }
    while(SSD.zout>SSD.ze);

    //==============================================================================================
	// do last output
    //==============================================================================================
    for(int k=0; k<nSols; k++)
    {
        ARD[k].Solution_update(SSD);

        if(outputs.save_final_spec)
        {
            string info=create_parameter_info(ARD[k].ASD.V.inputs, cosm.Get_T_CMB0());
            output_solution(all_outputs[k].Dn_file_f, info, ARD[k].SI, ARD[k].ASD.V);
        }
    }

    //==============================================================================================
    // do special outputs for reference case if requested
    //==============================================================================================
    if(inp_SPDE.special_outputs=="Greens")
    {
        output_Greens(all_outputs[0].path, exten, zs, SI0, ASD0.V);
        
        cout << "\n ====================================================="
             << "===================================================== \n" << endl;

        cout << " zh = " << settings.initial.z_h
             << " J_rho = " << ASD0.V.Get_Drho_rho()/settings.initial.f_h
             << " J_dist = " << ASD0.V.Get_Drho_rho_d()/settings.initial.f_h << endl;

        cout << "\n ====================================================="
             << "===================================================== " << endl;
    }

    //==============================================================================================
    if(inp_SPDE.special_outputs=="Greens-nu")
    {
        double x0=settings.initial.xinj;

        output_Greens_nu(all_outputs[0].path, exten, zs, x0,
                         SI0, ASD0.V,
                         ASD0.V.Get_Tg_eff_rho(),
                         ASD0.V.Get_Tg_eff_N(),
                         // distortion visibility function
                         //SI0.Drho_rho_ints/Drho_rho,
                         ASD0.V.Get_Drho_rho_d()/Drho_rho,
                         Drho_rho,
                         ASD0.V.x, ASD0.V.Dnx);

        double DN_N_shift    =ASD0.V.Get_DN_N_shift();
        double DN_N_f        =ASD0.V.Get_DN_N_tot();

        double Drho_rho_shift=ASD0.V.Get_Drho_rho_shift();
        double Drho_rho_f    =ASD0.V.Get_Drho_rho_tot();

        cout << "\n ====================================================="
             << "===================================================== \n" << endl;

        cout << " z = " << zs << " --> " << SSD.zout << endl;
        cout << " DN_N_shift= " << DN_N_shift << " DN_N_f " << DN_N_f
             << " J_N= " << DN_N_f/settings.initial.DN_N << endl;
        cout << " Drho_rho_shift= " << Drho_rho_shift << " Drho_rho_f " << Drho_rho_f
             << " J_rho_tot= " << Drho_rho_f/Drho_rho
             << " J_dist = " << ASD0.V.Get_Drho_rho_d()/settings.derived.Drho_rho_inj << endl;

        cout << " DG21_G21= " << SI0.DN_N_ints
             << " DG31_G31= " << SI0.Drho_rho_ints << endl;
        cout << " DT_Tg_shift= " << ASD0.V.Get_DT_Tg_shift_tot()
             << " DTg_Tz_rho_in= " << ASD0.V.Get_DTg_Tz_rho_in()
             << " DN_N_i= " << settings.initial.DN_N
             << " Drho_rho_i= " << settings.derived.Drho_rho_inj << endl;

        cout << "\n ====================================================="
             << "===================================================== " << endl;
    }

    //==============================================================================================
    //JDMOD: Added 21cm modelling output
    //==============================================================================================
    for(int k=0; k<nSols; k++)
        if(all_outputs[k].save_g21cm_info)
            ARD[k].Sol21cm.save_results(all_outputs[k].g21cm_file);

    //==============================================================================================
    // pass back info to calling program
    //==============================================================================================
    double Drho_rho_inj=settings.derived.Drho_rho_inj;

    for(int k=0; k<nSols; k++)
    {
        ODE_PDE_info &ASD=ARD[k].ASD;
        results[k].solver_mode=ARD[k].output_name();
        results[k].Drho_rho_inj=Drho_rho_inj;
        results[k].Drho_rho_d=ASD.V.Get_Drho_rho_d();

        if(hmode==2) results[k].f_X=settings.initial.f_X;

        results[k].Jmu=compute_mu(ASD.V.x10(), ASD.V.Dnx10(), ARD[k].SI.Tg, ARD[k].SI.Te)/ASD.mu_x10;
        results[k].Jd =ASD.V.Get_Drho_rho_d()/Drho_rho_inj;

        // from photon injection greens function paper [JC 2015 http://arxiv.org/abs/1506.06582]
        results[k].JN  =ASD.V.Get_DN_N_tot()/settings.initial.DN_N;
        results[k].Jrho=ASD.V.Get_Drho_rho_tot()/Drho_rho_inj;
        results[k].Tg_Tz=ASD.V.Get_Tg_Tz();
        results[k].Te_Tg=ASD.V.Get_Te_Tg();
        results[k].JrhoN=(ASD.V.Get_Drho_rho_tot()-(4.0/3.0)*ASD.V.Get_DN_N_tot())/Drho_rho_inj;
        
        // return info on distortion as a function of frequency
        results[k].update_Results(ASD.V, cosm.Get_T_CMB0());
        
        // save 21cm modeling
        results[k].Sol21cm.za  =ARD[k].Sol21cm.za;
        results[k].Sol21cm.TMa =ARD[k].Sol21cm.TMa;
        results[k].Sol21cm.TRa =ARD[k].Sol21cm.TRa;
        results[k].Sol21cm.TSa =ARD[k].Sol21cm.TSa;
        results[k].Sol21cm.dTba=ARD[k].Sol21cm.dTba;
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

    if(inp_SPDE.write_outputs>=0) outputs.close_files(); //JDMOD: option to supress outputs

    //==============================================================================================
	// clear all memory
    //==============================================================================================
    ARD.clear();

    if(RP.show_messages>=0) cout << " Main run complete. " << endl;

    return;
}

//==================================================================================================
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inp_SPDE,
                                  Cosmos &cosm, Results_Data &results)
{
    vector<Results_Data> results_loc;
    Solve_Thermalization_Problem(inp_SPDE, cosm, results_loc);

    results=results_loc[0];

    return;
}

//==================================================================================================
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inp_SPDE, Cosmos &cosm)
{
    vector<Results_Data> results_loc;
    Solve_Thermalization_Problem(inp_SPDE, cosm, results_loc);

    return;
}

//==================================================================================================
//==================================================================================================
