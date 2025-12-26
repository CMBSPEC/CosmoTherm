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
    vector<vector<double>> Kompaneets_matrix = FH_read_matrix(Komp_data+"Y" + to_string(n_max) + "/MkF.dat");
    
    // adding col/rows of nulls for theta and mu
    Kompaneets_matrix.insert(Kompaneets_matrix.begin(), 1, vector<double>(Kompaneets_matrix[0].size(), 0.0));
    for (vector<double>& row : Kompaneets_matrix)
    {
        row.insert(row.begin(), 1, 0.0);
        row.push_back(0.0);
    }
    
    return Kompaneets_matrix;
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
    vector<vector<double>> Boost_matrix_temp = transpose_matrix(FH_read_matrix(Komp_data+"Y" + to_string(n_max) + "/OF.dat"));

    vector<double> row(n_max+2, 0);
    vector<vector<double>> Boost_matrix(n_max+2, row);

    if(prune)
    {
        // copy only mu and y_n coefficient to prune all the small entries that should be == 0
        for(int i=0; i<n_max; i++) Boost_matrix[i+1][i]=Boost_matrix_temp[i+1][i];
        for(int i=0; i<n_max+2; i++)
        {
            Boost_matrix[i][n_max]=Boost_matrix_temp[i][n_max];
            Boost_matrix[i][n_max+1]=Boost_matrix_temp[i][n_max+1];
        }
    }
    // using full matrix
    else Boost_matrix=Boost_matrix_temp;
        
    // adding col/rows of nulls for theta and mu
    Boost_matrix.insert(Boost_matrix.begin(), 1, vector<double>(Boost_matrix[0].size(), 0.0));
    for (vector<double>& row : Boost_matrix)
        row.insert(row.begin(), 1, 0.0);
    
    // this is the effect of boosting on the theta_bg term
    if(corr_Theta) Boost_matrix[0][0] = 3.0;
    // always include Y-sourcing
    Boost_matrix[1][0] = 1.0;

    return Boost_matrix;
}

//====================================================================================================================================//
// read Doppler matrix MD = MB (MB-3)
//====================================================================================================================================//
vector<vector<double>> FH_read_MD_matrix(int n_max, bool prune)
{
    vector<vector<double>> Boost_matrix = FH_read_MB_matrix(n_max, 1, prune);
    vector<vector<double>> Doppler_matrix = Boost_matrix;
    
    vector<double> MBc(n_max+3, 0.0); // col of MB
    // MB*MB
    for(int c=0; c<n_max+3; c++)
    {
        for(int r=0; r<n_max+3; r++)
            MBc[r]=Boost_matrix[r][c];
        
        vector<double> dumv=M_dot_V(Boost_matrix, MBc);
        for(int r=0; r<n_max+3; r++) Doppler_matrix[r][c]=dumv[r];
    }
    // subtract -3MB
    for(int r=0; r<n_max+3; r++)
        for(int c=0; c<n_max+3; c++)
            Doppler_matrix[r][c]+=-3.0*Boost_matrix[r][c];

    return Doppler_matrix;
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
