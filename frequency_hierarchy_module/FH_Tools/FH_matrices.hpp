//============================================================================//
// Author: Tom Kite (April 2022) and JC
// Last modification: Dec 2025
// University of Manchester
// All rights reserved.
//============================================================================//
// Dec 2025: introduced genera FH matrix setup routines [JC]

#ifndef FH_MATRICES_H
#define FH_MATRICES_H

//============================================================================//
// Includes
//============================================================================//
#include <string>
#include <vector>

using namespace std;

vector<vector<double>> FH_read_matrix(string);
vector<vector<double>> FH_read_MK_matrix(int n_max);
vector<vector<double>> FH_read_MB_matrix(int n_max, bool prune=1);
vector<vector<double>> FH_read_MD_matrix(int n_max, bool prune=1);

vector<double> M_dot_V(const vector<vector<double>>&, const vector<double>&);
ostream& operator<<(ostream& os, const vector<vector<double>>& mat);
void FH_show_matrix(const vector<vector<double>>& mat);

//============================================================================//
// distortion energy integrals according to Eq. (2.9) of https://arxiv.org/abs/2210.09327
//============================================================================//
const vector<double> FH_eta_S=
{ 1.0000000000000000, 5.3996232391327225, 7.8245761440243128, 10.874021754667309,
  14.674039247579290, 19.390281988986294, 25.247565278182984, 32.547064051278447,
  41.674774454552236, 53.101867889114172, 67.391251923721124, 85.233227817766770,
  107.51654396877434, 135.39645694835540, 170.29973509741420, 213.89544219705301,
  268.23144111626821, 0.4561442592067352};

const vector<double> FH_epsilon_S=
{4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0,
 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0,
 4.0, 0.7139505015007930};

//============================================================================//
//============================================================================//
#endif
