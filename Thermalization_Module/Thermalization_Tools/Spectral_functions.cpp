//==================================================================================================
//
// Purpose: provide simple spectral functions like G, Y, M that appear often
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2015
// last modification   : Nov  2017
//
//==================================================================================================

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Spectral_functions.h"

using namespace std;

//==================================================================================================
//
// spectral functions
//
//==================================================================================================
//double one_minus_exp_mx(double x) // == 1 - exp(-x)
//{
//    //==============================================================================================
//    // for small x use series expansion for 1-exp(-x)
//    //==============================================================================================
//    if(x<=0.001) return x*(1.0+(-0.5+(1.0/6+(-1.0/24+(1.0/120-1.0/720*x)*x)*x)*x)*x);
//    else return 1.0-exp(-x);
//}

double one_plus_2_np(double x)   // == 1 + 2 np  == xi(x) in CosmoTherm paper
{ return (1.0+exp(-x))/one_minus_exp_mx(x); }

double m_np_1_plus_np(double x)  // == -np(1+np) == zeta(x) in CosmoTherm paper
{ return -exp(-x)/pow(one_minus_exp_mx(x), 2); }

    
//==================================================================================================
//double nbb_func(double x){ return exp(-x)/one_minus_exp_mx(x); }          // == 1/[exp(x)-1]

double nG_func(double x){ return x*exp(-x)/pow(one_minus_exp_mx(x), 2); } // == x np(1+np)

double nY_func(double x){ return nG_func(x)*(x*(1.0+exp(-x))/one_minus_exp_mx(x)-4.0); }

double nM_func(double x){ return nG_func(x)*(alpha_mu-1.0/x); }

//==================================================================================================
double temperature_shift_pre(double x, double DT_T) // == npl[x /(1+DT_T)]-npl[(x)]
{
    double xs=x/(1.0+DT_T);
    double gh =one_minus_exp_mx(x );
    double ghs=one_minus_exp_mx(xs);

    return exp(-xs)*one_minus_exp_mx( x*DT_T/(1.0+DT_T) )/gh/ghs;
}

double temperature_shift(double x, double DT_T) // == npl[x*(1+DT_T)]-npl[(x)]
{
    double xs=x*(1.0+DT_T);
    double gh =one_minus_exp_mx(x );
    double ghs=one_minus_exp_mx(xs);

    return exp(-xs)*one_minus_exp_mx( -x*DT_T )/gh/ghs;
}

//double temperature_shift_pre(double x, double DelT) // == npl[x /(1+DelT)]-npl[(x )]
//{
//    double gh=one_minus_exp_mx(x);
//    double G=x*exp(-x)/gh/gh;
//    return G*DelT*(1.0+DelT*(0.5*x*(1.0+exp(-x))/gh-1.0));
//}
//
//double temperature_shift(double xp, double DelT) // == npl[xp*(1+DelT)]-npl[(xp)]
//{
//    double gh=one_minus_exp_mx(xp);
//    double Gs=xp*exp(-xp)/gh/gh;
//    return -Gs*DelT*(1.0-0.5*DelT*xp*(1.0+exp(-xp))/gh);
//}

//==================================================================================================
//
// various spectral functions
//
//==================================================================================================
double G_func(double x){ return pow(x, 4)*exp(-x)/pow(one_minus_exp_mx(x), 2); }

double Y_func(double x){ return G_func(x)*(x*(1.0+exp(-x))/one_minus_exp_mx(x)-4.0); }

double M_func(double x){ return G_func(x)*(alpha_mu-1.0/x); }

//==================================================================================================
//==================================================================================================
