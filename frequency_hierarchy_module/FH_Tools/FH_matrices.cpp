//====================================================================================================================================//
// Author: Tom Kite (April 2022) and JC
// Last modification: Dec 2025
// University of Manchester
// All rights reserved.
//====================================================================================================================================//
// Dec 2025: introduced genera FH matrix setup routines [JC]

#include <iomanip>
#include <algorithm>
#include <utility>
#include <stdlib.h>
#include <fstream>
#include <string>

#include "routines.h"
#include "freq_hierarchy.hpp"

// Global path for frequency hierarchy matrices (single definition)
std::string Komp_data = (string)THERMALIZEPATH+"./frequency_hierarchy_module/matrices-v2.0/";

using namespace std;

//====================================================================================================================================//
vector<vector<double>> FH_read_matrix(string fname)
{
    ifstream ifile{ fname.c_str() };
    if(!ifile) throw_error("FH_read_matrix", "Unable to open input file " + fname, 1);

    vector<vector<double>> rval;

    string line;
    while (getline(ifile, line))
    {
        stringstream ss{line};
        double temp;
        vector<double> row;
        while (ss >> temp)
            row.push_back(temp);
        rval.push_back(row);
    }

    ifile.close();
    return rval;
}

//====================================================================================================================================//
// read Kompaneets mixing matrix
//====================================================================================================================================//
// The mixing matrix describes how the yn are coupling among eachother and to mu.
// The matrix has n_max+1 columns [y0, y1,..., ynmax] and n_max+2 rows [all yn + mu]
// To complete the matrix one has to add col/rows of nulls for theta and mu
//====================================================================================================================================//
vector<vector<double>> FH_read_MK_matrix(int n_max)
{
    // reading matrix
    vector<vector<double>> mixing_matrix = FH_read_matrix(Komp_data+"Y" + to_string(n_max) + "/MkF.dat");
    
    // adding col/rows of nulls for theta and mu
    mixing_matrix.insert(mixing_matrix.begin(), 1, vector<double>(mixing_matrix[0].size(), 0.0));
    for (vector<double>& row : mixing_matrix)
    {
        row.insert(row.begin(), 1, 0.0);
        row.push_back(0.0);
    }
    
    return mixing_matrix;
}

//====================================================================================================================================//
// read boost matrix
//====================================================================================================================================//
// The boost matrix describes how the yn are coupling among eachother and to theta and mu.
// The matrix has n_max+2 columns and rows [y0, y1,..., ynmax, mu]
// To complete the matrix one has to add col/rows for the coupling to theta [see Eq. 2.9 in https://arxiv.org/abs/2210.15308]
//====================================================================================================================================//
vector<vector<double>> FH_read_MB_matrix(int n_max, bool corr_Theta, bool prune)
{
    // reading matrix
    // Comment: for the transposed matrix was stored... [TK/JC]
    vector<vector<double>> boost_matrix_temp = transpose_matrix(FH_read_matrix(Komp_data+"Y" + to_string(n_max) + "/OF.dat"));

    vector<double> row(n_max+2, 0);
    vector<vector<double>> boost_matrix(n_max+2, row);

    if(prune)
    {
        // copy only mu and y_n coefficient to prune all the small entries that should be == 0
        for(int i=0; i<n_max; i++) boost_matrix[i+1][i]=boost_matrix_temp[i+1][i];
        for(int i=0; i<n_max+2; i++)
        {
            boost_matrix[i][n_max]=boost_matrix_temp[i][n_max];
            boost_matrix[i][n_max+1]=boost_matrix_temp[i][n_max+1];
        }
    }
    // using full matrix
    else boost_matrix=boost_matrix_temp;
        
    // adding col/rows of nulls for theta and mu
    boost_matrix.insert(boost_matrix.begin(), 1, vector<double>(boost_matrix[0].size(), 0.0));
    for (vector<double>& row : boost_matrix)
        row.insert(row.begin(), 1, 0.0);
    
    // this is the effect of boosting on the theta_bg term
    if(corr_Theta) boost_matrix[0][0] = 3.0;
    // always include Y-sourcing
    boost_matrix[1][0] = 1.0;

    return boost_matrix;
}

//====================================================================================================================================//
vector<double> M_dot_V(const vector<vector<double>>& mat, const vector<double>& vec)
{
    //if (mat[0].size() != vec.size()) throw_error("", "This happened", 1);

    vector<double> rval(mat.size(), 0.0);
    for (size_t i{0}; i<mat.size(); ++i)
    {
        for (size_t j{0}; j<mat[i].size(); ++j)
        {
            rval[i] += mat[i][j] * vec[j];
        }
    }

    return rval;
}

ostream& operator<<(ostream& os, const vector<vector<double>>& mat)
{
    for (size_t i{0}; i<mat.size(); ++i)
    {
        if (i == 0) os << " / ";
        else if (i+1 == mat.size()) os << " \\ ";
        else os << "|  ";

        for (size_t j{0}; j<mat[i].size(); ++j)
            os << left << setw(14) << setprecision(8) << mat[i][j];

        if (i == 0) os << "\\ ";
        else if (i+1 == mat.size()) os << "/ ";
        else os << " |";

        if (i+1!=mat.size()) os << endl;
    }
    return os;
}

void FH_show_matrix(const vector<vector<double>>& mat)
{
    for(int row=0; row<(int)mat.size(); row++)
    {
        cout << " row = " << row << " || ";
        
        for(int col=0; col<(int)mat[row].size(); col++)
            cout << mat[row][col] << " ";
        
        cout << endl;
    }

    return;
}

//====================================================================================================================================//
//====================================================================================================================================//
