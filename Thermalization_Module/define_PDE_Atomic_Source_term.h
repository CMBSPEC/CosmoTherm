//====================================================================================================================
//
// Purpose: Setup Atomic source term part
//
//====================================================================================================================
//
// Author: Jens Chluba
// first implementation: Nov 2017
// last modification   : Apr 2018
///
//====================================================================================================================

#ifndef DEFINE_ATOMIC_S_T_H
#define DEFINE_ATOMIC_S_T_H

//====================================================================================================================
#include <vector>
#include "Cosmos.h"
#include "define_PDE.h"

using namespace std;

void compute_source_terms_atomic(double z, Cosmos &cosm, int nShells,
                                 const vector<double> &xarr,    // frequency array from CosmoTherm
                                 const vector<double> &Dnarr,   // input distortion from CosmoTherm
                                 double Tg, double Te,
                                 bool do_bb, bool do_fb,
                                 const vector<double> &xat_arr, // frequency array for atomic transition distortion
                                 vector<double> &dnx_dz,        // atomic emission
                                 double &b1s_HI, double &b1s_HeII,
                                 bool include_HeII, bool do_output=0);

void compute_sigma_atomic(double z, Cosmos &cosm, int nShells,
                          const vector<double> &xarr,
                          double Tg, double Te,
                          bool do_bb, bool do_fb,
                          vector<double> &sigma,
                          bool include_HeII, bool do_output=0);

void compute_sigmaLyc_atomic(double z, Cosmos &cosm, int nShells,
                             const vector<double> &xarr,
                             double Tg, double Te,
                             vector<double> &sigma,
                             bool include_HeII, bool do_output=0);

void compute_Lyc_terms_atomic(double z, Cosmos &cosm, int nShells, int Z,
                              const vector<double> &xarr,
                              double Tg, double Te,
                              vector<double> &C, vector<double> &D,
                              bool do_output=0);

//====================================================================================================================
double compute_T_atomic(double z,
                        const vector<double> &xarr,
                        const vector<double> &yarr,
                        const vector<double> Int_li,
                        double phi, int nShells,
                        const vars_PDE_def &DEF);

double compute_T_atomic_drho(double z,
                             const vector<double> &xarr,
                             const vector<double> &yarr,
                             const vector<double> Int_li,
                             int nShells,
                             const vars_PDE_def &DEF);

//====================================================================================================================
struct Solution_Info
{
    double z, Tg, Te;
    int nx;
    vector<double> xa, ya; // frequency-dependent solution
};

struct Evolve_Atomic_line_spectrum_Solver_Info
{
    PDE_Stepper_Data PDE;
    Cosmos *cosm;
    int nShells; bool do_bb, do_fb;
    
    // solutions for Dn0
    Solution_Info Sol_interpol;
    Solution_Info Sol;
    Solution_Info Solm1;
    Solution_Info Solm2;
    
    // solutions for Dn1
    Solution_Info Sol1;          // PDE solution using Dn0 to compute atomic source
    Solution_Info Sol1_simp;     // simple quasi-analytic solution (does not work at high z)
    vector<double> dnx_dz;
    double Dphi1;
    double b1s_HI, b1s_HeII;

    // define frequency grid settings
    int nx1;
    double xmin, xmax, dlnx;
    
    // PDE solver variables
    double theta;
    
    //================================================================================
    // default values set through constructors. This will do adiabatic heating case
    //================================================================================
    Evolve_Atomic_line_spectrum_Solver_Info()
    {
        nx1=1000;
        xmin=1.0e-5; xmax=150.0;
        theta=0.51;
        Dphi1=0.0;
    }
    
    Evolve_Atomic_line_spectrum_Solver_Info(int nx, double xl, double xm)
    {
        Evolve_Atomic_line_spectrum_Solver_Info();
        nx1=nx;
        xmin=xl; xmax=xm;
    }
};

int Evolve_Atomic_line_spectrum(double ze, double Te, double Tg,
                                const vector<double> &xarr,
                                const vector<double> &yarr,
                                Cosmos &cosm,
                                int nShells, bool do_bb, bool do_fb,
                                Evolve_Atomic_line_spectrum_Solver_Info &D,
                                vector<double> &x1a,
                                vector<double> &y1a, vector<double> &y1a_simp);

#endif
//====================================================================================================================
//====================================================================================================================



