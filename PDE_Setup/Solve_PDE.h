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
//==================================================================================================
// 11.02.2018: added structures to communicate run-parameters
// 09.11.2017: added general control of run parameters
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: added possibility to reset reference temperature
// 14.10.2013: changed step-size setting and update function for temperature shift

#ifndef Solve_PDE_H
#define Solve_PDE_H

#include "Cosmos.h"

//==================================================================================================
// these structure are used to pass on all the starting parameters to the PDE-problem setup. It is
// then converted to parameters in the 'inputs_PDE_def' structure that contains copies of the
// startup parameters but also additional derived parameters.
//==================================================================================================
struct common_Solve_PDE_def_PDE_vars
{
    // heating mode
    int heating_mode;

    // redshifts
    double zs, ze;

    // delta-function energy release around heating redshift z_h
    double f_h, z_h;
    
    // annihilation cases
    double f_ann;
    
    // decaying particle cases
    double f_X, z_X;
    
    // acoustic heating cases using approximations
    double A0, k0, nS, nrun;
    
    // photon injection problems
    double xinj, DN_N_inj;
    
    // constant initialization for mu
    double mu_in;

    //================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //================================================================================
    common_Solve_PDE_def_PDE_vars()
    {
        heating_mode=0;
        zs=1.0e+7; ze=200.0;
        f_h=z_h=0;
        f_ann=0.0;
        f_X=z_X=0.0;
        A0=2.207e-9, k0=0.05; nS=0.96; nrun=0.0;
        xinj=DN_N_inj=0.0;
        mu_in=0.0;
    }
    
    //================================================================================
    void show_common_Solve_PDE_def_PDE_vars()
    {
        cout << " common_Solve_PDE_def_PDE_vars :: show_common_Solve_PDE_def_PDE_vars()" << endl;
        cout << " heating_mode= " << heating_mode << endl;
        cout << " zs= " << zs << " ze= " << ze << endl;
        cout << " f_h= " << f_h << " z_h= " << z_h << endl;
        cout << " f_ann= " << f_ann << endl;
        cout << " f_X= " << f_X << " z_X= " << z_X << endl;
        cout << " A0= " << A0 << " k0= " << k0
             << " nS= " << nS << " nrun= " << nrun << endl;
        cout << " xinj= " << xinj << " DN_N_inj= " << DN_N_inj << endl;
        cout << " mu_in= " << mu_in << endl;
        cout << endl;
        
        return;
    }
};

//==================================================================================================
// structure with additional information relevant to the Solve_PDE-part only
//==================================================================================================
struct inputs_Solve_PDE : common_Solve_PDE_def_PDE_vars
{
    // frequeny grid
    double xmin, xmax;
    int npts;

    // file for external heating rate
    string heating_file_name;
    
    // file name setup
    string path, addname;
    
    //================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //================================================================================
    inputs_Solve_PDE() : common_Solve_PDE_def_PDE_vars()
    {
        xmin=1.0e-5; xmax=100.0; npts=5000;
        heating_file_name="./dQdz.dat";
        path="./"; addname=".dat";
    }

    //================================================================================
    void show_Solve_PDE_pars()
    {
        show_common_Solve_PDE_def_PDE_vars();
        cout << " inputs_Solve_PDE :: show_Solve_PDE_pars() " << endl;
        cout << " xmin= " << xmin << " xmax= " << xmax << " npts= " << npts << endl;
        cout << " heating_file_name= " << heating_file_name << endl;
        cout << " path= " << path << " addname= " << addname << endl;
        cout << endl;

        return;
    }
};

//==================================================================================================
//
// General control of runs
//
//==================================================================================================
void Set_verbosity_PDE_Solver(int v);
void Silence_PDE_Solver();
void Do_careful_initial_part();        // if set, then the inital 0.02 of redshift range are sampled
                                       // very finely. This can be required for high accuracy

void No_careful_initial_part();

void Do_temperature_shift();
void No_temperature_shift();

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
void Solve_Thermalization_Problem(inputs_Solve_PDE &inputs_SPDEs, Cosmos &cosm,
                                  vector<double> &results);

void Solve_Thermalization_Problem(inputs_Solve_PDE &inputs_SPDE, Cosmos &cosm);

//==================================================================================================
//
// Solve the thermalization problem for energy release from acoustic modes
//
//==================================================================================================
void Solve_Thermalization_Problem_CKS(double xmin, double xmax, 
                                      double zs, double ze, 
                                      double nS, double n_run, double Axi,
                                      string source_file,
                                      int npts, Cosmos &cosm, 
                                      string &path, string &addname);

#endif

//==================================================================================================
//==================================================================================================
