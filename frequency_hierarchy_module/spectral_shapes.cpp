//============================================================================//
// Author: Tom Kite (May 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//


#include<vector>
#include<functional>

#include "spectral_shapes.hpp"

frequency_builder::frequency_builder(double xm, double xh, int n):
xmin{xm}, xmax{xh}, npts{n}
{
    xvals.clear();
    xvals.resize(npts, 0.0);
    init_xarr(xmin, xmax, &xvals[0], npts, 1, 0);

    reset_output();
}

void frequency_builder::add_spectrum(double amp, function<double(double)> func)
{
    for (int i{0}; i<npts; i++)
        output[i] += amp*pow(xvals[i], 3.0)*func(xvals[i]);
}

void frequency_builder::add_yvec(vector<double> amps)
{
    add_Ysz( amps[0] );
    for (int i{1}; i<(int)amps.size()-2; ++i)
        add_Yn( amps[i], i );
    add_M( amps[amps.size()-2] );
    add_G( amps[amps.size()-1] );
}

void frequency_builder::reset_output()
{
    output.clear();
    output.resize(npts, 0.0);
}
