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

//==================================================================================================
// Standards
//==================================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>
#include <sstream>

//==================================================================================================
// required libs
//==================================================================================================
#include "routines.h"
#include "Solution_handling.h"

//==================================================================================================
// find index with x~10 and x~5
//==================================================================================================
void Solution_Data::init(int nx)
{
    this->nx=nx;
    x.resize(nx);
    Dnx.resize(nx, 1.0e-300);
}

void Solution_Data::init(const vector<double> &xa)
{
    x=xa;
    nx=(int)x.size();
    Dnx.resize(nx, 1.0e-300);

    // find index with x~10 and x~5
    find_frequency_indices_i10_i5();
}

void Solution_Data::find_frequency_indices_i10_i5()
{
    index_x10=0;
    do index_x10++;
    while(x[index_x10]<=10.0 && index_x10<nx);

    index_x5=0;
    do index_x5++;
    while(x[index_x5]<=5.0 && index_x5<nx);

    return;
}

void Solution_Data::update_Solution(double z, const double *y, int neq)
{
    this->z=z;
    
    // copy spectrum to local structures
    for(int k=0; k<nx; k++) Dnx[k]=y[k];

    // old system setup
    int ind_Te=nx;
    Drho=y[ind_Te];      // Drho is always used

    if(neq-nx>=4)
    {
        XHI  =y[ind_Te+1];
        XHeI =y[ind_Te+2];
        XHeII=y[ind_Te+3];
    }
    else XHI=XHeI=XHeII=-1.0;

    return;
}

//==================================================================================================
//==================================================================================================
