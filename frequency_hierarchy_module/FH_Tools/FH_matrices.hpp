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

vector<vector<double>> FH_read_Mk_matrix(int n_max);

void transpose_matrix_in_place(vector<vector<double>>&);
vector<double> M_dot_V(const vector<vector<double>>&, const vector<double>&);
ostream& operator<<(ostream& os, const vector<vector<double>>& mat);
void FH_show_matrix(const vector<vector<double>>& mat);

//============================================================================//
//============================================================================//
#endif
