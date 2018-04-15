//====================================================================================================================
//
// Author: Jens Chluba
// Johns Hopkins University && JBCA
// Date:     Aug-2014
// modified: Jan-2018
//
//====================================================================================================================
// 26.01.2018: Bug-fix: Lyc escape has to be dealt with outside of this when setting R1sc and S1s
// 08.01.2018: added escape probabilies and setup for pre-computed N1s solution
// 19.10.2017: Quadrupole lines removed; control of collisions added [JC]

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
#include <vector>

//====================================================================================================================
// Sparse-Matrix
//====================================================================================================================
#include "LA_solver.h"

using namespace std;

//====================================================================================================================
// relevant redshift dependent information
//====================================================================================================================
struct all_z_dep_vars
{
    double z, Tg, Te, TCMB, Hz;
    double NH, Ne, Np, NHI, NHeI, NHeII, NHeIII;
    double N1s, N1s_eq;          // N1s == ground-state of atom being used
    
    double sol_X2s, sol_X2p;
};

//====================================================================================================================
// Function to compute the row of the transition matrix. This is basically all ways to leave level i==row to
// other levels (corresponding to cols). By summing over all entries in each row, one can get the lifetime of
// level i==row. Thus, row_K[row] == Gamma at the end and all entries row_K[j!=row] are negatives of the partial
// rates from level i==row to j. The final transition matrix equation then is M * b = S (in vector form).
//====================================================================================================================
void Get_row_nl(int row, int neq, bool Lyn_esc,
                const all_z_dep_vars &D, Gas_of_Atoms &HIA,
                double (*Dn_n_f)(double), // pointer to the distortion model
                vector<double> &row_K, const vector<double> &Ric);

//====================================================================================================================
// Matrix setup (depends on Tg, Te, Ne, Np, NHeII, NeHeIII)
//--------------------------------------------------------------------------------------------------------------------
// N1s_mode == 0: b1s is computed internally
//          == 1: b1s is set to provided solution
// Lyn_esc  == 0: set Pesc = 1.0, 1: use Sobolev for Lyn
//====================================================================================================================
void compute_transition_matrix(int neq,
                               int N1s_mode, bool Lyn_esc,
                               const all_z_dep_vars &D, Gas_of_Atoms &HIA,
                               double (*Dn_n_f)(double), // pointer to the distortion model
                               const vector<double> &Ric_vec, Sparse_Matrix &Mat);

//====================================================================================================================
// add collisional ionization and set collisions
//====================================================================================================================
void l_changing_cols_off();
void n_changing_cols_off();
void i_changing_cols_off();
void Set_l_changing_cols(double fac=1.0);
void Set_n_changing_cols(double fac=1.0);
void Set_i_changing_cols(double fac=1.0);

void add_Cic_ci(double Te, double Ne, Gas_of_Atoms &HIA, vector<double> &Ric);

//====================================================================================================================
// escape probabilities and optical depths [ Pesc internally set to 1 @ z>50000 ]
//====================================================================================================================
double TM_tau_Lyn(int n, double Hz, double N1s, Gas_of_Atoms &HIA);
double TM_tau_Lyc(double Hz, double N1s, double Te, Gas_of_Atoms &HIA);
double TM_Pesc_Lyn(int n, double Hz, double N1s, Gas_of_Atoms &HIA);
double TM_Pesc_Lyc(double Hz, double N1s, double Te, Gas_of_Atoms &HIA);

//====================================================================================================================
//====================================================================================================================
