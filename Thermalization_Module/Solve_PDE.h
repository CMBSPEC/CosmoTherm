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
    bool include_Hubble;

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

    // atomic transitions
    bool include_Atomic_Source_term;
    int nShells;
    bool bb_trans, fb_trans;
    bool include_HeII;

    //================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //================================================================================
    common_Solve_PDE_def_PDE_vars()
    {
        heating_mode=0;
        include_Hubble=1;
        //
        zs=1.0e+7; ze=200.0;
        f_h=z_h=0;
        f_ann=0.0;
        f_X=z_X=0.0;
        A0=2.207e-9, k0=0.05; nS=0.96; nrun=0.0;
        xinj=DN_N_inj=0.0;
        mu_in=0.0;
        //
        include_Atomic_Source_term=0;
        nShells=0;
        bb_trans=0; fb_trans=0;
        include_HeII=0;
    }
    
    //================================================================================
    void show_common_Solve_PDE_def_PDE_vars()
    {
        cout << " common_Solve_PDE_def_PDE_vars :: show_common_Solve_PDE_def_PDE_vars()" << endl;
        cout << " heating_mode= " << heating_mode << endl;
        cout << " include Hubble term= " << include_Hubble << endl;
        cout << " zs= " << zs << " ze= " << ze << endl;
        cout << " f_h= " << f_h << " z_h= " << z_h << endl;
        cout << " f_ann= " << f_ann << endl;
        cout << " f_X= " << f_X << " z_X= " << z_X << endl;
        cout << " A0= " << A0 << " k0= " << k0
             << " nS= " << nS << " nrun= " << nrun << endl;
        cout << " xinj= " << xinj << " DN_N_inj= " << DN_N_inj << endl;
        cout << " mu_in= " << mu_in << endl;
        cout << " include Atomic Source term= " << include_Atomic_Source_term << endl;
        cout << " nShells= " << nShells
             << " add bound-bound =" << bb_trans
             << " add free-bound =" << fb_trans << endl;
        cout << " include He II =" << include_HeII << endl;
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
    
    // Settings for Grace output et al.
    bool Grace_video, Grace_file_save, Grace_JPEG_save;
    
    //================================================================================
    // default values set through constructor. This will do adiabatic heating case
    //================================================================================
    inputs_Solve_PDE() : common_Solve_PDE_def_PDE_vars()
    {
        xmin=1.0e-5; xmax=100.0; npts=5000;
        heating_file_name="./dQdz.dat";
        path="./"; addname=".dat";
        Grace_video=1; Grace_file_save=0; Grace_JPEG_save=0;
    }

    //================================================================================
    void show_Solve_PDE_pars()
    {
        show_common_Solve_PDE_def_PDE_vars();
        cout << " inputs_Solve_PDE :: show_Solve_PDE_pars() " << endl;
        cout << " xmin= " << xmin << " xmax= " << xmax << " npts= " << npts << endl;
        cout << " heating_file_name= " << heating_file_name << endl;
        cout << " path= " << path << " addname= " << addname << endl;
        cout << " show Grace video= " << Grace_video
             << " save Grace files= " << Grace_file_save
             << " save Grace JPEG= " << Grace_JPEG_save << endl;
        cout << endl;

        return;
    }
};

//==================================================================================================
// structure with information relevant to the def_PDE-part
//==================================================================================================
struct inputs_PDE_def : common_Solve_PDE_def_PDE_vars
{
    // extra parameters for delta function energy release
    double sig_h, t_h, dzh;
    
    // derived parameter decaying particle cases
    double Gamma_X;
    
    // derived parameter photon injection problems
    double Drho_rho_inj, sig_inj;
    
    // to pass on interpolation function for heating rate from file
    int mem_index_heating;
    
    //================================================================================
    // default values set through constructors. This will do adiabatic heating case
    //================================================================================
    inputs_PDE_def() : common_Solve_PDE_def_PDE_vars()
    {
        sig_h=t_h=dzh=0.0;
        Gamma_X=0.0;
        Drho_rho_inj=sig_inj=0.0;
        mem_index_heating=10001;
    }
    
    //================================================================================
    // copy values from base class
    //================================================================================
    inputs_PDE_def(const inputs_Solve_PDE &D) : inputs_PDE_def()
    {
        heating_mode=D.heating_mode;
        include_Hubble=D.include_Hubble;
        //
        zs=D.zs; ze=D.ze;
        f_h=D.f_h; z_h=D.z_h;
        f_ann=D.f_ann;
        f_X=D.f_X; z_X=D.z_X;
        A0=D.A0; k0=D.k0;
        nS=D.nS; nrun=D.nrun;
        xinj=D.xinj; DN_N_inj=D.DN_N_inj;
        mu_in=D.mu_in;
        //
        include_Atomic_Source_term=D.include_Atomic_Source_term;
        nShells=D.nShells;
        bb_trans=D.bb_trans; fb_trans=D.fb_trans;
        include_HeII=D.include_HeII;
    }
    
    //================================================================================
    void show_inputs_PDE_def()
    {
        show_common_Solve_PDE_def_PDE_vars();
        cout << " inputs_PDE_def :: show_inputs_PDE_def()"
        << " derived parameters " << endl;
        cout << " sig_h= " << sig_h << " t_h=" << t_h << " dzh= " << dzh << endl;
        cout << " Gamma_X= " << Gamma_X << endl;
        cout << " Drho_rho_inj= " << Drho_rho_inj << " sig_inj= " << sig_inj << endl;
        cout << " mem_index_heating= " << mem_index_heating << endl;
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
