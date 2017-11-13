//==================================================================================================
//
// Solve the thermalization problem for given initial spectrum
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Nov  2017
//
//==================================================================================================
// 09.11.2017: added general control of run parameters
// 03.04.2012: added runmode that starts with mu=const
// 08.04.2013: added possibility to reset reference temperature
// 14.10.2013: changed step-size setting and update function for temperature shift

#ifndef Solve_PDE_H
#define Solve_PDE_H

#include "Cosmos.h"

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
// Te_mode==0: no extra heating;   mode==1: DM annihilation; 
//    mode==2: decaying particles; mode==3: quasi-instantaneous injection
//    mode==4: damping of acoustic waves; mode==5: tabulated energy injection history
//
//==================================================================================================
void Solve_Thermalization_Problem(double xmin, double xmax,
                                  double zs, double ze, 
                                  int Te_mode, double f_ann, double z_h,
                                  int npts, Cosmos &cosm,
                                  string &path, string &addname, vector<double> &results);

void Solve_Thermalization_Problem(double xmin, double xmax,
                                  double zs, double ze,
                                  int Te_mode, double f_ann, double z_h,
                                  int npts, Cosmos &cosm,
                                  string &path, string &addname)
{
    vector<double> results;
    
    Solve_Thermalization_Problem(xmin, xmax, zs, ze, Te_mode, f_ann,
                                 z_h, npts, cosm, path, addname, results);
    
    return;
}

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
