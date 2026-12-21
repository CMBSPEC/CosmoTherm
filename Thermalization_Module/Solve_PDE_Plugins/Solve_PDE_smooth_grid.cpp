#include "Solve_PDE_smooth_grid.h"
#include <cmath>
#include <stdexcept>

//===== Smooth logarithmic wings outside an unchanged, uniformly spaced linear core. =====
namespace smooth_PDE_grid
{
    struct Wing
    {
        double boundary, endpoint, width, dx, density;
        int direction, cells;

        //----- Blend node density, not node positions. Quintic endpoint matching makes
        // density and its first two derivatives continuous at both ends of each blend. -----
        double log_part(double t) const
        {
            const double nodes[8]={0.09501250983763744,0.2816035507792589,
                0.4580167776572274,0.6178762444026438,0.7554044083550030,
                0.8656312023878318,0.9445750230732326,0.9894009349916499};
            const double weights[8]={0.1894506104550685,0.1826034150449236,
                0.1691565193950025,0.1495959888165767,0.1246289712555339,
                0.09515851168249278,0.06225352393864789,0.02715245941175409};
            double sum=0.0;
            for(int i=0;i<8;i++)
                for(int sign : {-1,1})
                {
                    double u=0.5*t*(1.0+sign*nodes[i]);
                    double blend=u*u*u*(10.0+u*(-15.0+6.0*u));
                    sum+=weights[i]*blend/(boundary+direction*width*u);
                }
            return 0.5*t*width*sum;
        }

        void components(double x, double &linear, double &logarithmic) const
        {
            double distance=direction*(x-boundary);
            double t=min(1.0, max(0.0, distance/width));
            linear=width/dx*(t-pow(t,4)*(2.5+t*(-3.0+t)));
            logarithmic=log_part(t);
            if(distance>width)
                logarithmic+=direction*log(x/(boundary+direction*width));
        }

        void normalize(int requested_cells, double requested_density)
        {
            double linear, logarithmic;
            components(endpoint,linear,logarithmic);
            cells=(requested_cells>0 ? requested_cells
                   : max(1,(int)ceil(linear+requested_density*logarithmic)));
            density=(cells-linear)/logarithmic;
            if(!(density>0.0) || !isfinite(density))
                throw invalid_argument("Smooth PDE grid: too few wing cells for the linear spacing.");
        }

        double node(int cell) const
        {
            if(cell==cells) return endpoint;
            //----- Invert in log x so the low-frequency tail retains relative precision.
            // Normalizing only the logarithmic contribution leaves the core spacing intact. -----
            double lo=0.0, hi=direction*log(endpoint/boundary);
            for(int iteration=0;iteration<64;iteration++)
            {
                double mid=0.5*(lo+hi), linear, logarithmic;
                components(boundary*exp(direction*mid),linear,logarithmic);
                if(linear+density*logarithmic<cell) lo=mid;
                else hi=mid;
            }
            return boundary*exp(direction*0.5*(lo+hi));
        }
    };
}

void init_PDE_xarr_log_linear_log_smooth(vector<double> &xarr, double xmin, double xmax,
                                        int npts, int HFdens, double x_lin_log,
                                        int verbosity)
{
    const double x_log_lin=0.1;
    if(!isfinite(xmin) || !isfinite(xmax) || !isfinite(x_lin_log)
       || !(0.0<xmin && xmin<x_log_lin && x_log_lin<x_lin_log && x_lin_log<xmax)
       || npts<16 || HFdens<=0)
        throw invalid_argument("Smooth PDE grid requires 0<xmin<0.1<x_lin_log<xmax, npts>=16 and HFdens>0.");

    int nlow=npts/4, nlinear=npts-2*nlow;
    double dx=(x_lin_log-x_log_lin)/(nlinear-1);
    smooth_PDE_grid::Wing low={x_log_lin,xmin,min(0.8*x_log_lin,x_log_lin-xmin),dx,0.0,-1,0};
    smooth_PDE_grid::Wing high={x_lin_log,xmax,min(0.2*x_lin_log,xmax-x_lin_log),dx,0.0,1,0};
    low.normalize(nlow-1,0.0);
    high.normalize(0,HFdens);

    xarr.clear();
    xarr.reserve(low.cells+nlinear+high.cells);
    for(int i=low.cells;i>0;i--) xarr.push_back(low.node(i));
    //----- Preserve the entire original linear interval, including both boundary nodes.
    // Blends lie only below x=0.1 and above x=x_lin_log; no core points are redistributed. -----
    for(int i=0;i<nlinear;i++)
        xarr.push_back(i==nlinear-1 ? x_lin_log : x_log_lin+i*dx);
    for(int i=1;i<=high.cells;i++) xarr.push_back(high.node(i));

    if(verbosity>=1)
        cout << " Smooth log-linear-log grid: " << xarr.size() << " points; linear x="
             << x_log_lin << " to " << x_lin_log << ", dx=" << dx
             << "; exterior blends x=" << x_log_lin-low.width << " to " << x_log_lin
             << " and " << x_lin_log << " to " << x_lin_log+high.width << endl;
}
