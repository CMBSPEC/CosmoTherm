//==================================================================================================
//
// Handing of solutions between various parts of the code
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: May 2021
// last modification   : May 2021
//
//==================================================================================================

#ifndef Solution_handling_H
#define Solution_handling_H

#include <sstream>
#include <iomanip>
#include <vector>

//==================================================================================================
//
// structure to communicate solution
//
//==================================================================================================
struct Solution_Data
{
    int nx;                  // number of frequency points
    double z;                // current redshift
    vector<double> x;        // x == hnu/kTg, where Tg scales as (1+z) but need not be == TCMB(z)
    vector<double> Dnx;      // Dnx  == nx-npl(x, Tg) is the distortion

    double Drho;             // Drho == Te/Tg - 1
    double XHI, XHeI, XHeII; // free particle fractions

    // info about frequency grid
    int index_x10, index_x5;        // index at which xarr[i]== 10 and 5

    void init(int nx);
    void init(const vector<double> &xa);
    
    Solution_Data()
    {
        nx=0;
        index_x10=index_x5=0;
        Drho=0.0;             // Drho is expected to be always used
        XHI=XHeI=XHeII=-1.0;  // values when solution is not using this
    }

    void find_frequency_indices_i10_i5();
    double x5(){ return x[index_x5]; }
    double x10(){ return x[index_x10]; }
    double Dnx5(){ return Dnx[index_x5]; }
    double Dnx10(){ return Dnx[index_x10]; }

    void update_Solution(double z, const double *y, int neq);
};

#endif

//==================================================================================================
//==================================================================================================
