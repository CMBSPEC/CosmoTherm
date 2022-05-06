//============================================================================//
// Author: Tom Kite (Nov 2021)                                                //
// Last modification: Dec 2021                                                //
// University of Manchester                                                   //
// All rights reserved.                                                       //
//============================================================================//

#ifndef T2_STACK
#define T2_STACK

#include <vector>
#include <string>
#include <iostream>
#include <fstream>

#include "routines.h"
#include "Integration_routines.h"

using namespace std;

class interpolation_slice
{
public:
    // Data content
    vector<double> x_vals;
    vector<double> y_vals;
    vector<vector<double>> z_vals;
    double z_min;
    double z_max;

    // Limits
    double x_min, x_max, y_min, y_max;

    // Spline pointers
    vector<int> mem_indices;

    // Constructors & Destructors
    interpolation_slice();
    virtual ~interpolation_slice();

    // Spline access
    virtual void construct_splines() = 0;
    virtual double eval(double x_in, double y_in) = 0;
};

class WT_slice : public interpolation_slice
{
public:
    WT_slice(string fname);
    ~WT_slice();

    void construct_splines();
    double eval(double x_in, double y_in);
};

class k2int_slice : public interpolation_slice
{
public:
    k2int_slice(string fname);
    ~k2int_slice();

    void construct_splines();
    double eval(double x_in, double y_in);
};

template<class T> class interpolation_stack
{
public:
    vector<T*> stack;

    interpolation_stack(string foldername);
    ~interpolation_stack();

    double eval(double x_in, double y_in, double zmin, double zmax);
};

// END OF HEADER //

//============================================================================//
//======================== interpolation_slice Class =========================//
//============================================================================//
inline interpolation_slice::interpolation_slice(){}

inline interpolation_slice::~interpolation_slice()
{
    for (size_t i=0; i<z_vals.size(); i++)
        z_vals[i].clear();
    z_vals.clear();
    x_vals.clear();
    y_vals.clear();
}


//============================================================================//
//============================= WT_slice Class =============================//
//============================================================================//
inline WT_slice::WT_slice(string fname)
{
    // Load data from file
    ifstream ifile(fname.c_str());
    if(!ifile) throw_error("WT_slice::WT_slice", "Unable to open input file " + fname, 1);

    int nx, ny;
    ifile >> nx;
    ifile >> ny;
    ifile >> z_min;
    ifile >> z_max;

    x_vals.resize(nx);
    y_vals.resize(ny);
    z_vals.resize(ny);

    for (int i=0; i<nx; i++)
        ifile >> x_vals[i];
    for (int j=0; j<ny; j++)
        ifile >> y_vals[j];

    for (int j=0; j<ny; j++)
    {
        vector<double> tmp(nx);
        for (int i=0; i<nx; i++)
            ifile >> tmp[i];
        z_vals[j] = tmp;
    }

    ifile.close();

    // Get limits
    x_min = x_vals[0];
    x_max = x_vals[x_vals.size()-1];
    y_min = y_vals[0];
    y_max = y_vals[y_vals.size()-1];

    construct_splines();
}

inline WT_slice::~WT_slice()
{
    for (size_t i=0; i<mem_indices.size(); i++)
        free_spline_JC(mem_indices[i]);
    mem_indices.clear();
}

inline void WT_slice::construct_splines()
{
    for (size_t i=0; i<x_vals.size(); i++)
        mem_indices.push_back(set_trivial_spline("WT_slice_" + to_string(i)));

    vector<double> lndky = log_arr(y_vals);
    for (size_t i=0; i<x_vals.size(); i++)
    {
        vector<double> vertical_data;
        vertical_data = get_col(z_vals, i);
        update_spline_coeffies_JC(mem_indices[i], lndky.size(), &lndky[0], &vertical_data[0], "WT_slice_" + to_string(i));
        vertical_data.clear();
    }

    lndky.clear();
}

inline double WT_slice::eval(double x_in, double y_in)
{
    // Only eval dk positive
    if (x_in > y_in)
        return eval(y_in, x_in);

    double lnk = log(x_in);
    double lnDk = log(y_in/x_in-1.0);

    // Check limits
    if (y_in/x_in-1.0 <= y_min*(1.0+1.0e-6))
        lnDk = log(y_min*(1.0+1.0e-6));
    else if (y_in/x_in-1.0 >= y_max*(1.0-1.0e-6) )
        return 0.0;

    if (x_in <= x_min*(1.0+1.0e-6))
        lnk = log(x_min*(1.0+1.0e-6));
    else if (x_in >= x_max*(1.0-1.0e-6))
        return 0.0;


    // interpolate result
    long unsigned int j_mem=0;
    locate_JC(&x_vals[0], x_vals.size(), x_in, &j_mem);

    int nint=4;
    vector<double> lka(nint), Wa(nint);
    while (j_mem>=x_vals.size()-nint) j_mem--;

    for(int k=0; k<nint; k++)
    {
        lka[k] = log(x_vals[k+j_mem]);
        Wa[k] = calc_spline_JC(lnDk, mem_indices[k+j_mem]);
    }

    double y, dy;
    polint_JC(&lka[0], &Wa[0], nint, lnk, nint-1, &y, &dy);

    return y;
}


//============================================================================//
//============================= k2int_slice Class ============================//
//============================================================================//
inline k2int_slice::k2int_slice(string fname)
{
    // Load data from file
    ifstream ifile(fname.c_str());
    if(!ifile) throw_error("k2int_slice::k2int_slice", "Unable to open input file " + fname, 1);

    int nx, ny;
    ifile >> nx;
    ifile >> ny;
    ifile >> z_min;
    ifile >> z_max;

    x_vals.resize(nx);
    y_vals.resize(ny);
    z_vals.resize(ny);

    for (int i=0; i<nx; i++)
        ifile >> x_vals[i];
    for (int j=0; j<ny; j++)
        ifile >> y_vals[j];

    for (int j=0; j<ny; j++)
    {
        vector<double> tmp(nx);
        for (int i=0; i<nx; i++)
            ifile >> tmp[i];
        z_vals[j] = tmp;
    }

    ifile.close();

    // Get limits
    x_min = x_vals[0];
    x_max = x_vals[x_vals.size()-1];
    y_min = y_vals[0];
    y_max = y_vals[y_vals.size()-1];

    construct_splines();
}

inline k2int_slice::~k2int_slice()
{
    for (size_t i=0; i<mem_indices.size(); i++)
        free_spline_JC(mem_indices[i]);
    mem_indices.clear();
}

inline void k2int_slice::construct_splines()
{
    for (size_t i=0; i<x_vals.size(); i++)
        mem_indices.push_back(set_trivial_spline("k2int_slice_" + to_string(i)));

    vector<double> lndky = log_arr(y_vals);
    for (size_t i=0; i<x_vals.size(); i++)
    {
        vector<double> vertical_data;
        vertical_data = get_col(z_vals, i);
        update_spline_coeffies_JC(mem_indices[i], lndky.size(), &lndky[0], &vertical_data[0], "k2int_slice_" + to_string(i));
        vertical_data.clear();
    }

    lndky.clear();
}

inline double k2int_slice::eval(double x_in, double y_in)
{
    double lnk1 = log(x_in);
    double lnk2 = log(y_in);

    // Check limits
    if (y_in <= y_min*(1.0+1.0e-6))
        lnk2 = log(y_min*(1.0+1.0e-6));
    else if (y_in >= y_max*(1.0-1.0e-6) )
        return lnk2 = log(y_min*(1.0-1.0e-6));

    if (x_in <= x_min*(1.0+1.0e-6))
        lnk1 = log(x_min*(1.0+1.0e-6));
    else if (x_in >= x_max*(1.0-1.0e-6))
        lnk1 = log(x_min*(1.0-1.0e-6));

    // interpolate result
    long unsigned int j_mem=0;
    locate_JC(&x_vals[0], x_vals.size(), x_in, &j_mem);

    int nint=4;
    vector<double> lka(nint), Wa(nint);
    while (j_mem>=x_vals.size()-nint) j_mem--;

    for(int k=0; k<nint; k++)
    {
        lka[k] = log(x_vals[k+j_mem]);
        Wa[k] = calc_spline_JC(lnk2, mem_indices[k+j_mem]);
    }

    double y, dy;
    polint_JC(&lka[0], &Wa[0], nint, lnk1, nint-1, &y, &dy);

    return y;
}

//============================================================================//
//======================== interpolation_slice Class =========================//
//============================================================================//
template<class T> interpolation_stack<T>::interpolation_stack(string foldername)
{
    // Read files
    vector<T*> tmp;
    int counter = 0;
    while (does_file_exist(foldername + "interpolation_slice_" + to_string(counter) + ".dat"))
    {
        tmp.push_back( new T(foldername + "interpolation_slice_" + to_string(counter) + ".dat"));
        counter++;
    }

    vector<int> order(tmp.size());
    for (int i=0; i<(int)order.size(); i++)
        order[i] = i;
    sort(order.begin(), order.end(), [tmp](int x, int y){ return tmp[x]->z_min < tmp[y]->z_min; } );

    for (int i=0; i<(int)order.size(); i++)
        stack.push_back(tmp[i]);

    tmp.clear();
    order.clear();
}

template<class T>
interpolation_stack<T>::~interpolation_stack()
{
    for (size_t i=0; i<stack.size(); i++)
        delete stack[i];

    stack.clear();
}

template<class T>
double interpolation_stack<T>::eval(double x_in, double y_in, double z_min, double z_max)
{
    if (z_max <= z_min)
        return 0.0;

    vector<double> WT(stack.size());
    vector<double> lnz(stack.size());

    for (size_t i=0; i<stack.size(); i++)
    {
        WT[i] = stack[i]->eval(x_in, y_in);
        lnz[i] = log(stack[i]->z_max);
    }

    for (size_t i=1; i<stack.size(); i++)
        WT[i] += WT[i-1];

    // interpolate result
    long unsigned int j_mem=0;
    double y_min, dy_min, y_max, dy_max;
    int nint=4;

    locate_JC(&lnz[0], lnz.size(), log(z_min), &j_mem);
    while (j_mem>=lnz.size()-nint) j_mem--;
    polint_JC(&lnz[j_mem], &WT[j_mem], nint, log(z_min), nint-1, &y_min, &dy_min);

    locate_JC(&lnz[0], lnz.size(), log(z_max), &j_mem);
    while (j_mem>=lnz.size()-nint) j_mem--;
    polint_JC(&lnz[j_mem], &WT[j_mem], nint, log(z_max), nint-1, &y_max, &dy_max);

    return y_max - y_min;
}

#endif
