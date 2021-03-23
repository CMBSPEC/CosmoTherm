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

//==================================================================================================
// for atomic source term
//==================================================================================================
#include "define_PDE_Atomic_Source_term.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;
using namespace ODE_solver;

//==================================================================================================
//
// General control of runs
//
//==================================================================================================
struct Run_parameters_PDE
{
    bool do_temperature_shift;      // default == 0
    double eps_thresh;              // default == 0.5, threshold for temperature shifting
    bool do_fine_start;             // default == 0
    bool num_jac_PDE;               // numerical derivative just for testing
    bool overshoot;                 // decide if overshooting is allowed
    
    // verbosity
    int show_messages;
    int glob_message_injection;

    // Xp and XHeII evolution
    bool do_XH_XHe;

    int output_count;

    // default values
    Run_parameters_PDE()
    {
        do_temperature_shift=0;
        eps_thresh=0.5;
        do_fine_start=0;
        overshoot=1;
        show_messages=0;
        glob_message_injection=0;
        num_jac_PDE=0;
        do_XH_XHe=0;
        output_count=0;
    }
};

//--------------------------------------------------------------------------------------------------
Run_parameters_PDE RP;

//--------------------------------------------------------------------------------------------------
// settings for output steps
//--------------------------------------------------------------------------------------------------
void Do_careful_initial_part()      // if set, then the inital 0.02 of redshift range are sampled
                                    // very finely. This can be required for high accuracy
{
    RP.do_fine_start=0;
    return;
}
void No_careful_initial_part(){ RP.do_fine_start=0; return; }

//--------------------------------------------------------------------------------------------------
// perform temperature shifts between outputs
//--------------------------------------------------------------------------------------------------
void Do_temperature_shift(){ RP.do_temperature_shift=1; return; }
void No_temperature_shift(){ RP.do_temperature_shift=0; return; }

//--------------------------------------------------------------------------------------------------
// flags for message output
//--------------------------------------------------------------------------------------------------
void Set_verbosity_PDE_Solver(int v){ RP.show_messages=v; return; }
void Silence_PDE_Solver(){ RP.show_messages=-1; return; }

//--------------------------------------------------------------------------------------------------
// control overshooting, overwriting internal setting
//--------------------------------------------------------------------------------------------------
void allow_overshooting(){ RP.overshoot=1; return; }
void no_overshooting(){ RP.overshoot=0; return; }

//==================================================================================================
//
// structure to communicate solution
//
//==================================================================================================
struct Solution_PDE_Data
{
    int npts;
    vector<double> xarr, yarr;
    vector<double> fp1, fm1;

    // info about frequency grid
    int index_x10, index_x5;        // index at which xarr[i]== 10 and 5
    
    Solution_PDE_Data()
    {
        index_x10=index_x5=0;
    }
};

struct General_Solution_info
{
    double z;
    double T0, Tz, Tg, Te;
    double ye, yg, Dye;

    General_Solution_info(double T0)
    {
        this->T0=T0;
        ye=yg=Dye=0.0;
    }

    void update_solution_info(double zn, double Drho_rho)
    {
        z=zn;
        Tz=T0*(1.0+zn);
        Tg=Tz*define_PDE::Get_Tg_fac();
        //Tg=define_PDE::Get_Tg();
        Te=(1.0+Drho_rho)*Tg;
        //Te=define_PDE::Get_Te();

        ye=define_PDE::Get_ye();
        Dye=define_PDE::Get_Dye();
        yg=define_PDE::Get_yg();
    }
};

//==================================================================================================
//
// these pointers are set in the main solver call and are used by
// void fcn_jac_PDE and void fcn_jac_PDE_CKS
//
//==================================================================================================
Solution_PDE_Data *Sol_ptr=NULL; // TODO: use new ODE solver that passes on parameters
PDE_Stepper_Data *PDE_ptr=NULL;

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
//
// Solve simple coupled equation for total energetics of problem
// TODO: move together with 'fcn_jac_energy'
//==================================================================================================
double Solve_global_energetics(double zs, double ze, Cosmos &cosm,
                               string path, string endname,
                               inputs_def_PDE &startup,
                               bool write_file)
{
    cout << " Computing solution for total energetics of the Universe. " << endl; 

    int neq=6;
    ODE_solver_Solution Sz_e(neq);
    ODE_solver_accuracies tols_e(neq);
    ODE_Solver_data ODE_Solver_info_PDE_e;
    
    tols_e.rel.resize(neq, 1.0e-6);
    tols_e.abs.resize(neq, 1.0e-80);
    
    Sz_e.z=zs;
    Sz_e.y[0]=0.0;
    Sz_e.y[1]=0.0;
    Sz_e.y[2]=0.0;
    Sz_e.y[3]=0.0;  // y == ln NX a^3  well before decay
    Sz_e.y[4]=0.0;  // y == ln NX a^3  well before decay
    Sz_e.y[5]=0.0;  // y == Drho/rho_tot

    ODE_Solver_set_up_solution_and_memory(Sz_e, tols_e, ODE_Solver_info_PDE_e, fcn_jac_energy, 0);

    ofstream ofile;
    if(write_file)
    {
        string fname=path+"./energetics"+endname;
        ofile.open(fname.c_str());
        ofile.precision(16);
    }
    
    double dz_z=1.0e-2;
    double zin=zs, zout, dz;
    do
    {
        //================================================================================
        // set step-size
        //================================================================================
        dz=-dz_z*zin;
        zout=max(ze, zin+dz);
        if(ze<=1.0 && zout-ze<1.0e-2) zout=ze;
        
        //================================================================================
        // do time-step
        //================================================================================
        // comment JC: might have to do finer resolution for Greens function cases
        //================================================================================
        ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, 0.2*fabs(zin-ze), Sz_e, ODE_Solver_info_PDE_e);
        
        if(write_file)
        {
            ofile << zout
                  << " " << fabs(Sz_e.y[0])
                  << " " << const_me_gr*fabs(Sz_e.y[0])*pow(1.0+zout, 3)
                  << " " << Sz_e.y[1] << " " << fabs(Sz_e.y[1])
                  << " " << const_me_gr*Sz_e.y[1]*pow(1.0+zout, 4)
                  << " " << const_me_gr*fabs(Sz_e.y[1])*pow(1.0+zout, 4)
                  << " " << Sz_e.y[2] << " " << fabs(Sz_e.y[2])
                  << " " << compute_Drho_rho(zout, zs)*cosm.rho_g_1_cm3(0.0) << " ";

            // decay scenarios
            vars_PDE_def &DEF=Get_def_PDE();
            double Gamma_X=DEF.inputs.initial.Gamma_dec;
            double xav=DEF.inputs.initial.x_dec/(1.0+zout);
            double ninj=exp(-xav)/one_minus_exp_mx(xav);
            double fac=G21_Int_pl/G31_Int_pl * xav * Gamma_X / cosm.H(zout) // /(1.0+zout)
                                             * exp( -pow((1.0+zout)/1.98e+6, 2.5) );
            double NXa3=exp(Sz_e.y[3]), NXa3stim=exp(Sz_e.y[4]);

            // NX solutions
            ofile  << NXa3 << " " << NXa3stim << " "
            // t_cos and t_dec which are essentially the integrals of dln NX a^3 / dz
                   << -Sz_e.y[3]/Gamma_X << " " << cosm.t(zout) << " "
                   << -Sz_e.y[4]/Gamma_X << " " << t_dec_stim(zout, DEF.inputs.initial.x_dec, cosm) << " "
            // dln rho a^4 / ln z for finj=1
                   << fac*NXa3 << " " << fac*(1.0+2.0*ninj)*NXa3stim << " "
            // ln rho a^4 for finj=1
                   << Sz_e.y[5]
                   << endl;
        }
        
        zin=zout;
    }
    while(zout>ze);

    if(write_file) ofile.close();
    ODE_Solver_info_PDE_e.clear();

    // save Dlnrho_finj1
    startup.derived.Dlnrho_finj1=Sz_e.y[5];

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
#include "./Solve_PDE_Plugins/Solve_PDE_outputs.cpp"

//==================================================================================================
//
// to compute solution for spectrum
//
//==================================================================================================
void fcn_jac_PDE(int *neq, double *z, double *y, double *f, int col)
{
    int nx=Sol_ptr->xarr.size();      // number of frequency points

    // copy spectrum to local structures
    for(int k=0; k<nx; k++) Sol_ptr->yarr[k]=y[k];
    
    // old system setup
    int ind_Te=nx;
    double Drho=y[ind_Te];
    double XHI  =(ind_Te+1<*neq ? y[ind_Te+1] : -1.0);
    double XHeI =(ind_Te+1<*neq ? y[ind_Te+2] : -1.0);
    double XHeII=(ind_Te+1<*neq ? y[ind_Te+3] : -1.0);

//    if(Get_def_PDE().runflags.use_Xi_solutions)
//    {
//        XHI=SSI_Xi.Get_DXHI(*z)+Get_def_PDE().cosm->X1s(*z);
//        XHeI=SSI_Xi.Get_DXHeI(*z)+Get_def_PDE().cosm->XHeI1s(*z);
//        XHeII=SSI_Xi.Get_DXHeII(*z)+Get_def_PDE().cosm->XHeII1s(*z);
//
//        //cout << *z << " " << XHI << " " << XHeI << " " << XHeII << endl;
//        include_level_departure_on();
//        include_departure_BB_on();
//    }
    
    PDE_CODE_def(*neq, *z, Sol_ptr->xarr, Sol_ptr->yarr, Drho, XHI, XHeI, XHeII, *PDE_ptr, f, col);
    //PDE_CODE_def_no_Drho(*neq, *z, Sol_ptr->xarr, Sol_ptr->yarr, Drho, *PDE_ptr, f, col);

//    include_level_departure_off();
//    include_departure_BB_off();

    return;
}

//==================================================================================================
//
// late evolution
//
//==================================================================================================
ODE_solver_Solution Sz_late;
ODE_solver_accuracies tols_late;
ODE_Solver_data ODE_Solver_info_late;
Distortion_solution DS_in, DS_out;

//==================================================================================================
void fcn_jac_late(int *neq, double *z, double *y, double *f, int col)
{
    int ind_Te=0;
    double Drho=y[ind_Te];
    double XHI  =(ind_Te+1<*neq ? y[ind_Te+1] : -1.0);
    double XHeI =(ind_Te+1<*neq ? y[ind_Te+2] : -1.0);
    double XHeII=(ind_Te+1<*neq ? y[ind_Te+3] : -1.0);

    PDE_CODE_def_late(*neq, *z, DS_in, DS_out, Drho, XHI, XHeI, XHeII, *PDE_ptr, y, f, col);

    return;
}

//==================================================================================================
void Solve_History_late(double zin, double zout,
                        double Dz_in, double Dz_max,
                        const vector<double> &xi,
                        ODE_solver_Solution &Sz_full)
{
    int nx=xi.size(), iTe=nx;

    //==================================================================================================
    // initial setup
    //==================================================================================================
    if(Sz_late.y.size()==0)
    {
        Sz_late.allocate_memory(4);
        tols_late.allocate_memory(4);
        tols_late.rel.resize(4, 1.0e-6);
        tols_late.abs.resize(4, 1.0e-40);

        Sz_late.z=zin;
        Sz_late.y[0]=Sz_full.y[iTe];
        Sz_late.y[1]=Sz_full.y[iTe+1];
        Sz_late.y[2]=Sz_full.y[iTe+2];
        Sz_late.y[3]=Sz_full.y[iTe+3];

        ODE_Solver_set_up_solution_and_memory(Sz_late, tols_late, ODE_Solver_info_late, fcn_jac_late, 1);

        DS_in.z=DS_out.z=zin;
        DS_in.init(nx);
        DS_out.init(nx);

        for(int i=0; i<nx; i++)
        {
            DS_in .x [i]=xi[i];
            DS_out.x [i]=xi[i];
            DS_in .Dn[i]=Sz_full.y[i];
            DS_out.Dn[i]=Sz_full.y[i];
        }
    }

    //==================================================================================================
    // evolve solution for rho, XHI, XHeI, XHeII
    //==================================================================================================
    double Dlnztot=log(zout)-log(zin);
    //double Dlnz=0.001;
    //int nlnz=(int)max(5, abs(Dlnztot)/Dlnz);
    int nlnz=4;
    double zs=zin, ze;
    vector<double> DDn(nx);

    for(int k=0; k<nlnz; k++)
    {
        ze=zs*exp(Dlnztot/nlnz);

        ODE_Solver_Solve_history(zs, ze, abs(ze-zs), abs(ze-zs), Sz_late, ODE_Solver_info_late);

        //for(int i=0; i<nx; i++) DDn[i]=DS_out.Dn[i]-DS_in.Dn[i];
        //output_Grace(zs, 0, DS_in.x, DS_in.Dn, DDn, DS_in.x, DDn, DDn, "", 1, 1, "");
        //wait_f_r();

        zs=ze;
        DS_in.z=DS_out.z;
        for(int i=0; i<nx; i++) DS_in.Dn[i]=DS_out.Dn[i];
    }

    //==================================================================================================
    // copy solution back
    //==================================================================================================
    for(int i=0  ; i<nx   ; i++) Sz_full.y[i]=DS_out.Dn[i];
    for(int i=iTe; i<iTe+4; i++) Sz_full.y[i]=Sz_late.y[i-iTe];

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
    // Setup ODE solver [in y-array Te comes right after PDE part --> y[nx] <--> Te]
    //==============================================================================================
    Sz.y[xa.size()]=define_PDE::Get_Drhoe();
    
    ODE_Solver_info_PDE.clear(); // memory was wasted when resetting Tg [JC: Nov 8th 2017]
    ODE_Solver_info_PDE.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE, RP.num_jac_PDE);

    return;
}

//==================================================================================================
//
// check if the difference between Te and Tg exceeds threshold
//
//==================================================================================================
struct Temperature_Shift_Data
{
    double Gv5;
    int last_reset, count_T_reset;
    double z_last_Tshift, eps;

    double Tgin0;    // initial temperature Tg
    double Tglast0;  // temperature at last shift
    double DTgin0;   //
    double DTgcurr0; //

    Temperature_Shift_Data()
    {
        last_reset=count_T_reset=0;
    }
};

//==================================================================================================
void check_temperature_shift(const Solution_PDE_Data &Sol_D,
                             const Run_parameters_PDE &RP,
                             double zin, double zs,
                             Temperature_Shift_Data &TSD,
                             ODE_solver_Solution &Sz,
                             ODE_solver_accuracies &tols,
                             ODE_Solver_data &ODE_Solver_info_PDE)
{
    TSD.DTgcurr0=define_PDE::Get_DTg_eff_N()/(1.0+zin);
    TSD.eps=fabs(TSD.DTgcurr0*(1.0+zin)/define_PDE::Get_Tg()
                *TSD.Gv5/(1.0e-50+Sol_D.yarr[Sol_D.index_x5]));

    //================================================================================
    // remove temperature shift if deemed best
    //================================================================================
    if(TSD.last_reset==0 && zs>5.0e+4 && zin!=zs && RP.do_temperature_shift)
    {
        if(RP.show_messages>=1) cout << " eps = " << fabs(TSD.eps) << endl;

        if(zin>=8.0e+4 && fabs(TSD.eps)>=RP.eps_thresh)
        {
            reset_CMB_temperature(Sol_D.xarr, Sz, tols, ODE_Solver_info_PDE, 1);
            TSD.z_last_Tshift=zin;
        }
        else if(5.0e+4<zin || zin<8.0e+4)
        {
            reset_CMB_temperature(Sol_D.xarr, Sz, tols, ODE_Solver_info_PDE, 1);
            TSD.Tglast0=define_PDE::Get_Tg()/(1.0+zin);
            if(TSD.count_T_reset++ == 5) TSD.last_reset=1;

            TSD.z_last_Tshift=zin;
        }
        else if(zin<=5.0e+4) TSD.last_reset=2;
    }
}

//==================================================================================================
void show_message_temperature_shift(double zs, double zout, int nx,
                                    const Run_parameters_PDE &RP,
                                    const Temperature_Shift_Data &TSD,
                                    const General_Solution_info &GSI,
                                    ODE_solver_Solution &Sz)
{
    double y_lower=Sz.y[0];
    double y_upper=Sz.y[nx-1];

    cout << " " << zs << " --> " << zout << " # " << RP.output_count
         << " " << y_lower << " " << y_upper
         << " " << Sz.y.back() << " " << GSI.Te
         << scientific
         << "\n Teff = " << define_PDE::Get_Tg_eff_rho()
         << " TeffN = " << define_PDE::Get_Tg_eff_N()
         << " Tgin0 = " << TSD.Tgin0 << " Tglast0 " << TSD.Tglast0
         << " Tz0  = " << GSI.Tz/(1.0+zout)
         << "\n DTgin0 = " << TSD.DTgin0 << " DTgcurr0 = " << TSD.DTgcurr0
         << endl;

    return;
}

//==================================================================================================
//
// step-size control
//
//==================================================================================================
double set_dz_step(double zs, double zin, double dz_z, double dz_z_curr,
                   double dz, double zout,
                   Run_parameters_PDE &RP,
                   const Temperature_Shift_Data &TSD,
                   const inputs_def_PDE &inp_def_PDE)
{
    int hmode=inp_def_PDE.initial.heating_mode;
    
    //================================================================================
    // start with smaller steps initally [if wanted / needed]
    //================================================================================
    if(RP.do_fine_start && zout>zs*min(0.98, 1.0 - 2*dz_z) && hmode!=9)
    {
        //dz_z_curr=dz_z/20.0; // very safe. This was used previously
        dz_z_curr=dz_z/5.0;
    }
    
    //================================================================================
    // if there is some quasi-instantaneous energy release: resolve well in z
    //================================================================================
    if(hmode==3 || hmode==7)
    {
        double z_h=inp_def_PDE.initial.z_h, dz_h=inp_def_PDE.derived.dz_h, dsig_zh=fabs(dz_h/z_h);

        // to make sure one is not missing the peak of heating
        if(fabs(zout-z_h)<=1.3*dz_z*z_h) dz_z_curr=dsig_zh;
        
        if(fabs(zout-z_h)<=3.0*dz_h)
        {
            dz_z_curr=dsig_zh/20.0;
            
            if(RP.glob_message_injection==0 && fabs(zout-z_h)<=3.0*dz_h)
            {
                cout << " beginning of energy injection epoch" << endl << endl;
                RP.glob_message_injection=1;
            }
        }
        else if(RP.glob_message_injection==1)
        {
            cout << " end of energy injection epoch" << endl << endl;
            RP.glob_message_injection=2;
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
    //if(inp_def_PDE.initial.include_Atomic_Source_term && zout<=1.0e+4 && zout>=1.0e+3)
    //    dz_z_curr=min(dz_z_curr, 0.005);
 
    //================================================================================
    // check if a smaller / larger step-size is better. This uses the dependence on
    // the speed at which the temperature shift increases as criterion
    //================================================================================
    double Dz_fac=1.0;
    if(zin<zs*0.9999 && hmode!=9 && zin!=TSD.z_last_Tshift)
    {
        double deps_dz=TSD.eps/(zin-TSD.z_last_Tshift);
        double dz_est=-RP.eps_thresh/fabs(deps_dz);
        Dz_fac=max(min(dz_est/dz, 1.5), 0.5);
        if(Dz_fac<1.1 && Dz_fac>0.9) Dz_fac=1.0;
        
        if(RP.show_messages>=2)
            cout << " estimated Dz " << dz_est << " " << dz << " " << Dz_fac << endl;
    }
    
    dz_z_curr=max(min(dz_z_curr*Dz_fac, 0.15), dz_z); // for 0.1 there was noise around z~2x10^3

    if(inp_def_PDE.initial.include_Atomic_Source_term && zout<1.8e+3) dz_z_curr=0.01;
    
    //================================================================================
    // at late times when comptonization is slow, determine things using position
    // of photon injection line, if this mode is activated
    //================================================================================
    //if(zin<5.0e+4) dz_z_curr=min(dz_z_curr, 0.1);
    //if(zin<1.0e+4) dz_z_curr=min(dz_z_curr, 0.05);
    if(zin<2.0e+2) dz_z_curr=min(dz_z_curr, 0.30);
    
    return dz_z_curr;
}

//==================================================================================================
//
// maximal order of ODE solver
//
//==================================================================================================
int Set_maxorder_ODE(const initial_def_PDE_vars &inp_dPDE, double zin)
{
    int maxorder=6;                                // maximal order of implicit scheme

    if(inp_dPDE.include_Lyc_absorption && zin<1.0e+5) maxorder=4;
    if(inp_dPDE.include_Lyc_absorption && zin<1.0e+4) maxorder=3;
    if(inp_dPDE.include_Lyc_absorption && zin<5.0e+3) maxorder=2;

    if(inp_dPDE.include_photon_injection_decay && zin<1.0e+5) maxorder=4;
    if(inp_dPDE.include_photon_injection_decay && zin<1.5e+4) maxorder=3;

    return maxorder;
}

//==================================================================================================
//
// overshooting settings
//
//==================================================================================================
double Set_zcrit_ODE(const initial_def_PDE_vars &inp_dPDE, double zin, double zout)
{
    if(!RP.overshoot) return zout;

    double zcrit=0.0; //( RP.do_XH_XHe ? zout : 0.0 ); zout; //

    if(inp_dPDE.include_Lyc_absorption && zin<=1.5e+4) zcrit=zout;
    if(inp_dPDE.include_photon_injection_decay && zin<=1.5e+4) zcrit=zout;

    // without this, the heating part might be missed
    if(inp_dPDE.heating_mode==3 || inp_dPDE.heating_mode==7) zcrit=zout;

    return zcrit;
}

//==================================================================================================
//
// call solver to get solutions at different redshifts
//
//    mode==0: no extra heating;
//    mode==1: DM annihilation;
//    mode==2: decaying particles;
//    mode==3: quasi-instantaneous injection
//    mode==4: damping of acoustic waves;
//    mode==5: tabulated energy injection history
//    mode==6: const mu=1.4 Drho/rho at zi
//    mode==7: delta-function energy release to determine Greens-function
//    mode==8: open mode at this point
//    mode==9: photon injection Greens function with initial setting
//
//==================================================================================================
void Solve_Thermalization_Problem(const inputs_Solve_PDE &inp_SPDE, Cosmos &cosm,
                                  vector<double> &results)
{
    initial_def_PDE_vars inp_dPDE=inp_SPDE.def_PDE_vars;
    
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
    // general variables
    //==============================================================================================
    RP.output_count=0;

    const double dz_z=3.0e-4; double Drho_rho=1.0e+300;
    
    bool solve_g_energetics=1;                  // solve overall energy release energetics first
                                                // or not. Below, this is automatically deactivated
                                                // for hmode==6 and hmode==9.
   
    int nODE=1+(inp_dPDE.evolve_Xe ? 3 : 0);    // add three equations [HI, HeI and HeII]

    //==============================================================================================
    // control of output
    //==============================================================================================
    File_outputs outputs;
    if(inp_SPDE.write_outputs==0) outputs.save_final_spec=0;
    if(inp_SPDE.write_outputs>=1) outputs.save_final_spec=1;
    if(inp_SPDE.write_outputs>=2) outputs.save_temp_sol=1;
    if(inp_SPDE.write_outputs>=3) outputs.save_Xi_Drho_sol=1;
    if(inp_SPDE.write_outputs> 3) outputs.save_rest=1;
    if(inp_dPDE.evolve_Xe       ) outputs.save_Xe_etc=1;
    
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
    else if(hmode==9){ exten+=".Greens_nu"; }
    else throw_error("Solve_Thermalization_Problem", "this runmode does not exist. Exiting.");

    if(inp_dPDE.include_photon_injection_decay) exten+=".photon_inj";
        
    exten+=".PDE_ODE";
    exten+=inp_SPDE.addname;
    
    //==============================================================================================
    // Setup memory and initial grid, as well as the PDE solver
    //==============================================================================================
    Solution_PDE_Data Sol_D;
    PDE_Stepper_Data PDE_D;
    vars_PDE_def RTVars;
    Set_vars_PDE_def(RTVars);
    
    ODE_solver_Solution Sz;
    ODE_solver_accuracies tols;
    ODE_Solver_data ODE_Solver_info_PDE;
    
    if(hmode!=9) init_PDE_memory_and_grid(Sol_D, inp_SPDE);
    else init_PDE_memory_and_grid_phot_inj(Sol_D, inp_SPDE);
    
    init_PDE_Solver(Sol_D.xarr, nODE, cosm, zs, PDE_D, Sz, tols);
    
    //==============================================================================================
    // to use these functions in fcn for ODE def
    //==============================================================================================
    Sol_ptr=&Sol_D;
    PDE_ptr=&PDE_D;

    //==============================================================================================
	// load dQ/dz/rho from file
    //==============================================================================================
    // pass on interpolation information for external heating function
    if(hmode==5)
        startup.initial.mem_index_heating=load_energy_injection_history(inp_SPDE.heating_file_name);
    
    if(hmode==6 || hmode==9) solve_g_energetics=0;

    //==============================================================================================
    // Solve for total energetics
    //==============================================================================================
    if(solve_g_energetics)
    {
        initialze_PDE_def_vars(zs, ze, Sol_D.xarr, Sol_D.yarr, cosm, startup, Drho_rho, 0, 0);
        
        Drho_rho=Solve_global_energetics(zs, ze, cosm, path, exten, startup, outputs.save_rest);
    }

    //==============================================================================================
    // Setup initial variables for PDE setup routine; here also the initial spectrum is computed.
    // The initial spectrum depends on the chosen runmode.
    //==============================================================================================
    initialze_PDE_def_vars(zs, ze, Sol_D.xarr, Sol_D.yarr, cosm, startup, Drho_rho, 0, 1);
    initialze_PDE_Integral_weights(Sol_D.xarr, PDE_D.LG.Int_li);
    
    //==============================================================================================
    // to access all initial data set for PDE problem (defined in define_PDE.h)
    //==============================================================================================
    inputs_def_PDE settings=Get_inputs_def_PDE();
    write_parameter_info(path, exten, cosm, inp_SPDE, settings);
    
    //==============================================================================================
    // Setup ODE solver
    //==============================================================================================
    int nx=Sol_D.xarr.size();
    int neq=Sz.y.size();

    Sz.z=zs;
    for(int i=0; i<nx; i++) Sz.y[i]=Sol_D.yarr[i];
    Sz.y[nx]=define_PDE::Get_Drhoe();
    // initialize extra equations
    if(nODE>1){
        RP.do_XH_XHe=1;
        Sz.y[nx+1]=cosm.X1s(zs);
        Sz.y[nx+2]=cosm.XHeI1s(zs);
        Sz.y[nx+3]=cosm.XHeII1s(zs);
    }

    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE, fcn_jac_PDE, RP.num_jac_PDE);
    
    //==============================================================================================
	// prepare grace output
    //==============================================================================================
#ifdef GRACE_DEFINED
	if(output_GRACE) prepare_Grace(write_JPEG_GRACE, Sol_D.xarr.back());
#endif
    
    //==============================================================================================
    // open files for main outputs
    //==============================================================================================
    open_files_SPDE(path, exten, outputs);

    //==============================================================================================
    // output simple redshift dependent functions
    //==============================================================================================
    if(outputs.save_rest) output_fz_functions(outputs.f_z_file, zs, ze, cosm);

    //==============================================================================================
    // store some information relevant to run
    //==============================================================================================
    General_Solution_info Sol_info_z(cosm.TCMB(0));
    Sol_info_z.update_solution_info(zs, Sz.y[nx]);
    double Tg=Sol_info_z.Tg, Te=Sol_info_z.Te;

    //----------------------------------------------------------------------------------------------
    // compute mu(x==10)
    //----------------------------------------------------------------------------------------------
    double mu_x10=compute_mu(Sol_D.xarr[Sol_D.index_x10], Sz.y[Sol_D.index_x10], Tg, Te);

    // use estimated value of mu0 instead of == 0
    if(hmode==3 || hmode==7){ mu_x10=1.401*Drho_rho; cout << " estimated mu== " << mu_x10 << endl; }

    //==============================================================================================
    // output initial condition
    //==============================================================================================
    if(output_spec)
        output_solution(RP.output_count++, path, exten, Sol_info_0, Sol_D.xarr, Sz.y);

    //==============================================================================================
	// save initial temperatures and temperature difference
    //==============================================================================================
    Temperature_Shift_Data TSD;
    TSD.Gv5=nG_func(Sol_D.xarr[Sol_D.index_x5]);  // x exp(x)/(exp(x)-1)^2
    TSD.Tgin0  =define_PDE::Get_Tg()/(1.0+zs);
    TSD.Tglast0=define_PDE::Get_Tg()/(1.0+zs);
    TSD.DTgin0=(define_PDE::Get_Tg()-define_PDE::Get_Tz())/(1.0+zs);
    
    cout << " Entering PDE run. " << endl;
    
    //==============================================================================================
    // arrays for atomic transition spectrum
    //==============================================================================================
    vector<double> xat_arr, Dn_atomic, Dn_atomic_S;
    int nptsx=settings.initial.nptsx;
    Evolve_Atomic_line_spectrum_Solver_Info Dn1_Solver_Data(nptsx, Sol_D.xarr[0], Sol_D.xarr.back());

//    //==============================================================================================
//    // setup for independent Xi solution
//    //==============================================================================================
//    dODE_Xi.init(cosm, zs, inp_dPDE.include_collisions, inp_dPDE.include_Lyc_absorption);
//    SSI_PDE.update_Solution_Info(zs, Sz.y[nx], define_PDE::Get_Tg(), 0, 0, 0);
//    vars_PDE_def RTVars_II=RTVars;
//    RTVars_II.runflags.use_Xi_solutions=1; // use the precomputed solutions here
    ODE_solver_Solution Sz_II=Sz;
//    ODE_Solver_data ODE_Solver_info_PDE_II;
//    ODE_Solver_set_up_solution_and_memory(Sz, tols, ODE_Solver_info_PDE_II, fcn_jac_PDE, RP.num_jac_PDE);

    //==============================================================================================
    // output to grace (JPEG)
    //==============================================================================================
#ifdef GRACE_DEFINED
    if (!(RP.output_count%GR_output_step) && output_GRACE && GraceIsOpen())
        
        output_Grace(zs, write_JPEG_GRACE,
                     Sol_D.xarr, Sz.y, Sz_II.y,
                     Sol_D.xarr, Sz.y, Sz.y,
                     exten, RP.output_count, hmode, path);
#endif
    
    //==============================================================================================
    //
	// the main run
    //
    //==============================================================================================
    double zin=zs, zout=zs, dz=0.0, dz_z_curr=dz_z;
    double time_fac=2.0; // increase time factor to have more intermediate outputs
    double z_last_Tshift=zs;
    do
    {
        //================================================================================
        // check if the difference between Te and Tg becomes large. If so, shift to new
        // reference blackbody and restart calculation
        //================================================================================

        //================================================================================
        // find optimal dz. This depends on runmodes, so please check function
        //================================================================================
        dz_z_curr=set_dz_step(zs, zin, dz_z, dz_z_curr, dz, zout, RP, TSD, settings);
        
        //================================================================================
        // control of redshift variables TODO: move to separate function
        //================================================================================
        //if(zin<=3000.0) time_fac=100.0;
        //if(zin<=1500.0) time_fac=4.0;
        //if(RP.do_XH_XHe && zin<=10000.0) time_fac=25.0;
        
        if(inp_dPDE.include_Lyc_absorption)
        {
            update_errors_Lyc_all(Sol_D.xarr, Sz, define_PDE::Get_Tg(),
                                  cosm, zin, tols, ODE_Solver_info_PDE);
            
            if(zin<=5.0e+5) time_fac=10.0;
            if(zin<=1.5e+3) time_fac=15.0;
        }

        if(inp_dPDE.include_photon_injection_decay)
        {
            update_errors_photon_inject(Sol_D.xarr, settings.initial.x_dec,
                                        Sz, tols, ODE_Solver_info_PDE);
            
            if(zin<=5.0e+5) time_fac=5.0;
            if(zin<=1.5e+3) time_fac=10.0;
            if(zin<=2.0e+2) time_fac=15.0;
        }
        
        if((inp_dPDE.include_Lyc_absorption || inp_dPDE.include_photon_injection_decay) && zin<=1.0e+4)
        //if((inp_dPDE.include_Lyc_absorption || inp_dPDE.include_photon_injection_decay) &&
        //   (zin<=1.5e+5 && settings.initial.x_dec/(1.0+zin)>1.0e+3))
        {
            time_fac=1.0;
            int nref=nx-30, Dnref=4;
            double xfac=Sol_D.xarr[nref]/Sol_D.xarr[nref-Dnref];
            //(1+zin)/(1+zout)==xfac <--> zout == (1+zin)/xfac-1.0
            dz_z_curr=(xfac-1.0)/xfac*(1.0+zin)/zin;
        }

        //================================================================================
        // set redshift variables
        //================================================================================
        dz=-dz_z_curr*zin/time_fac;
        zout=max(ze, zin+dz);

        //double Dzm=fabs(0.25*zin);      // maximal and minimal step;
        double Dzm=fabs(zin);           // maximal and minimal step;
        double Dzl=fabs(dz)/1.0e+4;     // usually enough to just use dz

        if(RP.show_messages>=2)
            cout << scientific << " zout= " << zout
                 << " dz_z_curr = " << dz_z_curr << " dz_z = " << dz_z
                 << " Dzm = " << Dzm << " Dzl = " << Dzl
                 << " dsig_zh= " << settings.derived.sig_h/(1.0+settings.initial.z_h) << endl;
        
        if(RP.show_messages>=1)
            cout << scientific
                 << " DN/N= " << define_PDE::Get_DG21_G21()
                 << " Drho/rho= " << define_PDE::Get_DG31_G31()
                 << " Tg= " << define_PDE::Get_Tg() << endl;
        
        //================================================================================
        //
        // do time-step. This really is where all the action is happening
        //
        //================================================================================

        //--------------------------------------------------------------------------------
        // maximal order of implicit scheme [usually 6 but depends on mode]
        //--------------------------------------------------------------------------------
        int maxorder=Set_maxorder_ODE(inp_dPDE, zin);

        //--------------------------------------------------------------------------------
        // control overshooting [no overshooting for zcrit == zout]
        //--------------------------------------------------------------------------------
        double zcrit=Set_zcrit_ODE(inp_dPDE, zin, zout);
            
        //================================================================================
        // this is where the ODE is solved
        //================================================================================
        if(zin>=inp_SPDE.zlate)
            ODE_Solver_Solve_history_PDE_ODE_OAE(zin, zout, zcrit, Dzl, Dzm, Sz,
                                                 ODE_Solver_info_PDE, nODE, 0, maxorder);

        else Solve_History_late(zin, zout, Dzl, Dzm, Sol_D.xarr, Sz);

        //================================================================================
        // approximate update for ye-parameter & Gi integrals
        //================================================================================
        fcn_jac_PDE(&neq, &zout, &Sz.y[0], &Sz.dy[0], -1);
        update_ye(zout, dz);
        update_DGi_Integrals(Sol_D.xarr, Sz.y);

        //================================================================================
        // check for nan and inf
        //================================================================================
        double DlnG21=define_PDE::Get_DG21_G21();
        if(isinf(DlnG21) || isnan(DlnG21))
            throw_error("Solve_Thermalization_Problem", "code crashed nan/inf", 2);

//        //================================================================================
//        // solve independent Xi
//        //================================================================================
//        SSI_PDE.update_Solution_Info(zout, Sz.y[nx], define_PDE::Get_Tg(),
//                                     define_PDE::Get_dXHI1s_dz_phot(),
//                                     define_PDE::Get_dXHeI1s_dz_phot(),
//                                     define_PDE::Get_dXHeII1s_dz_phot());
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
//        update_ye(zout, dz);
//        update_DGi_Integrals(Sol_D.xarr, Sz_II.y);
//
//        //================================================================================
//        // return to the usual run settings
//        //================================================================================
//        Set_vars_PDE_def(RTVars);

        //================================================================================
        Sol_info_z.update_solution_info(zout, Sz.y[nx]);
        Tg=Sol_info_z.Tg; Te=Sol_info_z.Te;

        //================================================================================
        if(RP.show_messages>=3)

            show_message_temperature_shift(zs, zout, nx, RP, TSD, Sol_info_z, Sz);

        if(RP.show_messages>=1)
        {
            cout << "\n ====================================================="
                 << "===================================================== \n" << endl;
            
            cout << " z= " << zout
                 << " DG21_G21= " << define_PDE::Get_DG21_G21()
                 << " DG31_G31= " << define_PDE::Get_DG31_G31()
                 << " xinj= " << settings.initial.xinj
                 << " x_dec= " << settings.initial.x_dec << endl;
            cout << " DT_Tg_shift= " << define_PDE::Get_DT_Tg_shift_tot()
                 << " DTg_Tz_in= " << define_PDE::Get_DTg_Tz_i()
                 << " DTg_N_Tz_in= " << define_PDE::Get_DTg_N_Tz_i()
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
            double Tg_eff=define_PDE::Get_Tg_eff_rho();
            
            output_temperature_solution(outputs.Te_file, zout, Te, Tg, Tz, Tg_eff, cosm);
            output_ye_solution(outputs.ye_file, zout, ye, Dye, yg);
        }

        if(outputs.save_Xi_Drho_sol)
        {
            output_rho_solution(outputs.rho_file, zout);
            output_Xi_solution(outputs.Xi_file, zout, cosm);
        }
        
        //================================================================================
        // write spectral distortion
        //================================================================================
        if(output_spec && !(RP.output_count%output_step_spec))
        {
            output_solution(RP.output_count, path, exten, Sol_info_z, Sol_D.xarr, Sz.y);
            
            output_solution_with_analytics(RP.output_count, path, exten,
                                           zout, Tg, Te, Sol_D.xarr, Sz.y, cosm);
        }

        //================================================================================
        // compute atomic source term and write output to file
        //================================================================================
        if(inp_dPDE.include_Atomic_Source_term) // && zin<1.0e+6 && zin>700.0)
        {
            Evolve_Atomic_line_spectrum(zout, Te, Tg, Sol_D.xarr, Sz.y, cosm,
                                        inp_dPDE.nShells, inp_dPDE.bb_trans, inp_dPDE.fb_trans,
                                        Dn1_Solver_Data, xat_arr, Dn_atomic, Dn_atomic_S);
        }

        //================================================================================
        // output to grace (JPEG)
        //================================================================================
#ifdef GRACE_DEFINED
        if (!(RP.output_count%GR_output_step) && output_GRACE && GraceIsOpen())
            
            output_Grace(zout, write_JPEG_GRACE,
//                         Sol_D.xarr, Sz_II.y, Sz.y,
                         Sol_D.xarr, Sz.y, Sz_II.y,
                         xat_arr, Dn_atomic, Dn_atomic_S,
                         exten, RP.output_count, hmode, path);
#endif
        
        RP.output_count++;
        
        if(RP.show_messages>=2) cout << endl;

        //================================================================================
        // output extra equations solution
        //================================================================================
        if(outputs.save_Xe_etc) //TODO: move to separate function
        {
            if(!RP.do_XH_XHe)
            {
                Sz.y[nx+1]=cosm.X1s(zout);
                Sz.y[nx+2]=cosm.XHeI1s(zout);
                Sz.y[nx+3]=cosm.XHeII1s(zout);
            }

            std::ostringstream str;
            str << zout << " ";
            str << Sz.y[nx+1] << " " << 1.0-Sz.y[nx+1] << " ";
            str << Sz.y[nx+2] << " " << Sz.y[nx+3] << " "
                << cosm.fHe()-Sz.y[nx+2]-Sz.y[nx+3] << " ";
            // Xe
            str << 1.0-Sz.y[nx+1]+2.0*(cosm.fHe()-Sz.y[nx+2])-Sz.y[nx+3] << " "
                << cosm.Xe(zout) << " ";
            // Te
            str << Te << " " << Te/Tg << " Drho= " << Te/Tg-1.0 << " ";
            // remaining solutions [if added]
            //for(int n=4; n<nODE; n++) str << Sz.y[nx+n] << " ";
            str << " Ly-c: "
                << define_PDE::Get_dXHI1s_dz_phot() << " "
                << define_PDE::Get_dXHeI1s_dz_phot() << " "
                << define_PDE::Get_dXHeII1s_dz_phot() << " ";
            
            cout << " " << str.str() << endl;
            outputs.Xe_file << str.str() << endl;
        }

        output_Lyc_info(outputs.Lyc_file, zout, RTVars, Sz);

        zin=zout;
    }
    while(zout>ze);
    
    //==============================================================================================
	// do last output
    //==============================================================================================
    Sol_info_z.update_solution_info(zout, Sz.y[nx]);
    double DN_N_shift=0, DN_N_f=0, Drho_rho_shift=0, Drho_rho_f=0;

    if(outputs.save_final_spec)
    {
        string info=create_parameter_info(settings, cosm.Get_T_CMB0());
        output_solution(outputs.Dn_file, info, Sol_info_z, Sol_D.xarr, Sz.y);
    }

    //==============================================================================================
    if(hmode==7) output_Greens(path, exten, zs, settings.initial.z_h,
                               Sol_info_z,
                               define_PDE::Get_Tg_eff_rho(),
                               define_PDE::Get_Tg_eff_N(),
                               // distortion visibility function
                               //define_PDE::Get_DG31_G31()/Drho_rho,
                               define_PDE::Get_Drho_rho_d()/Drho_rho,
                               Sol_D.xarr, Sz.y);

    //==============================================================================================
    if(hmode==9)
    {
        double x0=settings.initial.xinj;
        output_Greens_nu(path, exten, zs, x0,
                         Sol_info_z,
                         define_PDE::Get_Tg_eff_rho(),
                         define_PDE::Get_Tg_eff_N(),
                         // distortion visibility function
                         //define_PDE::Get_DG31_G31()/Drho_rho,
                         define_PDE::Get_Drho_rho_d()/Drho_rho,
                         Drho_rho,
                         Sol_D.xarr, Sz.y);

        DN_N_shift    =3.0*define_PDE::Get_DT_Tg_shift_tot();
        DN_N_f        =3.0*define_PDE::Get_DT_Tg_shift_tot() +define_PDE::Get_DG21_G21();
        
        Drho_rho_shift=4.0*define_PDE::Get_DT_Tg_shift_tot();
        Drho_rho_f    =4.0*define_PDE::Get_DT_Tg_shift_tot() +define_PDE::Get_DG31_G31();
        
        cout << "\n ====================================================="
             << "===================================================== \n" << endl;

        cout << " z = " << zs << " --> " << zout << endl;
        cout << " DN_N_shift= " << DN_N_shift << " DN_N_f " << DN_N_f
             << " J_N= " << DN_N_f/settings.initial.DN_N_inj << endl;
        cout << " Drho_rho_shift= " << Drho_rho_shift << " Drho_rho_f " << Drho_rho_f
             << " J_rho_tot= " << Drho_rho_f/Drho_rho
             << " J_dist = " << define_PDE::Get_Drho_rho_d()/settings.derived.Drho_rho_inj << endl;
        
        cout << " DG21_G21= " << define_PDE::Get_DG21_G21()
             << " DG31_G31= " << define_PDE::Get_DG31_G31() << endl;
        cout << " DT_Tg_shift= " << define_PDE::Get_DT_Tg_shift_tot()
             << " DTg_Tz_in= " << define_PDE::Get_DTg_Tz_i()
             << " DN_N_i= " << settings.initial.DN_N_inj
             << " Drho_rho_i= " << settings.derived.Drho_rho_inj << endl;

        cout << "\n ====================================================="
             << "===================================================== " << endl;
    }

    //==============================================================================================
    // pass back some info
    //==============================================================================================
    double Jfunc=compute_mu(Sol_D.xarr[Sol_D.index_x10], Sz.y[Sol_D.index_x10],
                            Sol_info_z.Tg, Sol_info_z.Te)/mu_x10;
    results.push_back(Jfunc);

    if(hmode==9)
    {
        results.push_back(DN_N_f/settings.initial.DN_N_inj);
        results.push_back(Drho_rho_f/settings.derived.Drho_rho_inj);
        results.push_back(define_PDE::Get_Drho_rho_d()/settings.derived.Drho_rho_inj);
        results.push_back((Drho_rho_f-(4.0/3.0)*DN_N_f)/settings.derived.Drho_rho_inj);
    }

    if(hmode==2 || 6)
    {
        results.push_back(define_PDE::Get_Drho_rho_d()/settings.derived.Drho_rho_inj);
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
    Sol_ptr=NULL;
    PDE_ptr=NULL;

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
#include "./Solve_PDE_Plugins/Solve_PDE_CKS.cpp"

//==================================================================================================
//==================================================================================================
