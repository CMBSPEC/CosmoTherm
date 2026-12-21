#ifndef COSMOTHERM_SOLVE_PDE_SMOOTH_GRID_H
#define COSMOTHERM_SOLVE_PDE_SMOOTH_GRID_H
#include "routines.h"

void init_PDE_xarr_log_linear_log_smooth(vector<double> &xarr, double xmin, double xmax,
                                        int npts, int HFdens, double x_lin_log=15.0,
                                        int verbosity=0);

#endif
