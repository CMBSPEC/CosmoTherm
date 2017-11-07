//===================================================================================
// Author: Jens Chluba & Rajat M. Thomas
// Date: July 2010
//===================================================================================
#ifndef LA_SOLVER_H
#define LA_SOLVER_H

#include <vector>

using namespace std;

struct Sparse_Matrix
{
    vector<double> A;
    vector<int> row;
    vector<int> col;
    vector<int> diags;
    vector<long int> row_start_index;
};

int Solve_LA_system(const Sparse_Matrix &Matrix, const vector<double> &b,
                    vector<double> &x, double tol, int verbose=0);

#endif
//===================================================================================
//===================================================================================
