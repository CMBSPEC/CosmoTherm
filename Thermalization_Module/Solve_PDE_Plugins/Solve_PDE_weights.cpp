//==================================================================================================
// preamble
//==================================================================================================
#include "Patterson.h"

//==================================================================================================
double Lagrange_Polynomial(double x, int m, int order, const double *xak)
{
    // xak[0, 1, ... ,order-1]
    // m is index of required term
    double lx=1.0;
    for(int k=0; k<=order; k++) lx*=(m!=k ? (x-xak[k])/(xak[m]-xak[k]) : 1.0);

    return lx;
}

//==================================================================================================
struct Lagrange_Polynomial_integral_data
{
    int m, order;
    double xbin;
    const double *xak;

    // to allow including additional weight function
    void *fp;
    double (*fcn)(double x, void *fp);

    Lagrange_Polynomial_integral_data()
    {
        m=order=0;
        xak=NULL;
        fp=NULL;
        fcn=NULL;
    }
};

double dLagrange_Polynomial_weight(double x, void *p)
{
    Lagrange_Polynomial_integral_data &d=*(Lagrange_Polynomial_integral_data *)p;
    //double fac=(d.fcn==NULL ? 1.0 : d.fcn(x, d.fp));
    double fac=pow(x/d.xbin, 3);

    return fac*Lagrange_Polynomial(x, d.m, d.order, d.xak);
}

void Lagrange_Polynomial_weights(int i, int order, const vector<double> &xa, vector<double> &w)
{
    // order == order of polynomial. This means order+1 points are used
    int nx=(int)xa.size();

    Lagrange_Polynomial_integral_data LD;
    LD.order=order;

    // define range round grid-point i
    double ishift=-order/2;
    while(i+ishift<0) ishift++;
    while(i+ishift+order>=nx) ishift--;

    // point to place in array that is required
    int istart=i+ishift;
    LD.xak=&xa[istart];
    LD.xbin=xa[i];

    // interval around bin is the same for all integrals
    double xl=(i==0    ? xa[0]     : (xa[i]+xa[i-1])/2.0);
    double xu=(i==nx-1 ? xa.back() : (xa[i]+xa[i+1])/2.0);
    double epsrel=1.0e-6, epsabs=1.0e-50;

    for(LD.m=0; LD.m<=order; LD.m++)
        w[istart+LD.m]+=Integrate_using_Patterson_adaptive(xl, xu, epsrel, epsabs,
                                                           dLagrange_Polynomial_weight, &LD);

    return;
}

void compute_all_Lagrange_Polynomial_weights(int order, const vector<double> &xa, vector<double> &w)
{
    int nx=(int)xa.size();
    w.resize(nx, 0.0);

    for(int i=0; i<nx; i++) Lagrange_Polynomial_weights(i, order, xa, w);

    return;
}

//==================================================================================================
//==================================================================================================

