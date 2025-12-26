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
vector<vector<double>> FH_read_MB_matrix(int n_max, bool corr_Theta, bool prune=1);
vector<vector<double>> FH_read_MD_matrix(int n_max, bool prune=1);

vector<double> M_dot_V(const vector<vector<double>>&, const vector<double>&);
ostream& operator<<(ostream& os, const vector<vector<double>>& mat);
void FH_show_matrix(const vector<vector<double>>& mat);

//============================================================================//
//============================================================================//
#endif
