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
    int nx;
    vector<double> xarr, yarr;

    // info about frequency grid
    int index_x10, index_x5;        // index at which xarr[i]== 10 and 5

    Solution_Data()
    {
        nx=index_x10=index_x5=0;
    }

    void find_frequency_indices_i10_i5();

    double x5(){ return xarr[index_x5]; }
    double x10(){ return xarr[index_x10]; }
    double y5(){ return yarr[index_x5]; }
    double y10(){ return yarr[index_x10]; }

    //    init_PDE_Stepper_Data(PDE_D, xarr.size());
    //    setup_Lagrange_interpolation_coefficients_O2_CODE(PDE_D, xarr, 1);
    //    reset_PDE_solver_variables();
};

//==================================================================================================
//
// Define PDE with CODE for thermalization problem
//
//==================================================================================================
struct PDE_solution
{
    int ni;
    vector<double> xi, yi;
    double Drho;
    double XHI, XHeI, XHeII;

    void init(int nx)
    {
    }

    void copy_solution(Solution_Data &SD)
    {
        //        int nx=SD.xarr.size();      // number of frequency points
        //
        //        // copy spectrum to local structures
        //        for(int k=0; k<nx; k++) d->Sol_D->yarr[k]=y[k];
        //
        //        // old system setup
        //        int ind_Te=nx;
        //        double Drho=y[ind_Te];
        //        double XHI  =(ind_Te+1<*neq ? y[ind_Te+1] : -1.0);
        //        double XHeI =(ind_Te+1<*neq ? y[ind_Te+2] : -1.0);
        //        double XHeII=(ind_Te+1<*neq ? y[ind_Te+3] : -1.0);
    }
};

#endif

//==================================================================================================
//==================================================================================================
