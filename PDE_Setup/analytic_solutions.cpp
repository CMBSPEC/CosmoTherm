//==================================================================================================
//
// Purpose: compute analytic solutions to Kompaneets equation etc
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification   : Oct  2013
//
//==================================================================================================
// 14.10.2013: modified effective temperature and mu expressions to make them numerically stable

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "analytic_solutions.h"

using namespace std;


//==================================================================================================
//
// simple conversion functions
//
//==================================================================================================
double one_minus_exp_mx_l(double x)
{
    //==============================================================================================
    // for small x use series expansion for 1-exp(-x)
    //==============================================================================================
    if(x<=0.001) return x*(1.0+(-0.5+(1.0/6+(-1.0/24+(1.0/120-1.0/720*x)*x)*x)*x)*x);
    else return 1.0-exp(-x);
}

double log_1_p_1_over_n_x_m1(double x, double Dn)
{
    double npl=exp(-x)/one_minus_exp_mx_l(x), Dn_n=Dn/npl;

    if(fabs(Dn_n)<=1.0e-4)
    {
        double D1=-one_minus_exp_mx_l(x)/x, D2=one_minus_exp_mx_l(2.0*x)/(2.0*x);
        double D3=-one_minus_exp_mx_l(3.0*x)/(3.0*x), D4=one_minus_exp_mx_l(4.0*x)/(4.0*x);
        double D5=-one_minus_exp_mx_l(5.0*x)/(5.0*x), D6=one_minus_exp_mx_l(6.0*x)/(6.0*x);
        return Dn_n*(D1+Dn_n*(D2+Dn_n*(D3+Dn_n*(D4+Dn_n*(D5+Dn_n*D6)))));
    }
    
    return log(1.0+1.0/(npl+Dn))/x-1.0;
}

//==================================================================================================
double compute_mu(double x, double Dnx, double Tg, double Te)
{
    //double npl=exp(-x)/one_minus_exp_mx_l(x);
    //return log(1.0/(Dnx+npl)+1.0)-x*Tg/Te;
    return ( (1.0-Tg/Te) + log_1_p_1_over_n_x_m1(x, Dnx) )*x;
}

//==================================================================================================
double compute_Tg_x(double x, double Dn, double Tg) 
{
    if(x>=0.01) return Tg/( 1.0+log_1_p_1_over_n_x_m1(x, Dn) );
    
    double npl=exp(-x)/one_minus_exp_mx_l(x), Dn_n=Dn/npl, DD1=1.0+Dn_n;
    return Tg*(DD1-Dn_n*x*( 0.5-(1.0+DD1)*x/(12.0*DD1)+x*x/(24.0*DD1*DD1) ) );
}

//==================================================================================================
double compute_DTg_x(double x, double Dn, double Tg) 
{   
    if(x>=0.01){ double GH=log_1_p_1_over_n_x_m1(x, Dn); return -Tg*GH/(1.0+GH); }
    
    double npl=exp(-x)/one_minus_exp_mx_l(x), Dn_n=Dn/npl, DD1=1.0+Dn_n;
    return Tg*Dn_n*( 1.0-x*( 0.5-(1.0+DD1)*x/(12.0*DD1)+x*x/(24.0*DD1*DD1) ) );
}

//==================================================================================================
//
// superposition of black bodies according to Burigana et al. 1991
//
//==================================================================================================
double glob_u, glob_phi, glob_xv;

double sup_bb_integrand(double logx)
{
    double u=glob_u, norm=1.0/sqrt(4.0*PI*u), xv=glob_xv, phi=glob_phi, xx=glob_xv+logx; 
    return norm/(exp(xx/phi)-1.0)*exp(-pow(log(xv/xx)+3.0*u, 2)/(4.0*u))/xx;
}

double superposition_of_bb(double x, double phi_0, double ye)
{
    if(fabs(ye)<1.0e-14) return 0.0;
    
    glob_u=ye;
    glob_xv=x;
    glob_phi=phi_0;
    
    double epsrel=1.0e-6, epsabs=1.0e-60;
    double a=x*min(1.0/20.0, exp(-200.0*ye))-x, b=x*min(20.0, exp(200.0*ye))-x;
    
    cout << " superposition_of_bb:: " << ye << " " << a << " " << b << endl;
    
    double r=Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, sup_bb_integrand);

    return r-1.0/(exp(x/phi_0)-1.0);
}

//==================================================================================================
//==================================================================================================
