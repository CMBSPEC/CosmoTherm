//==================================================================================================
//
// Computation of scalar window functions using approximate transfer functions.
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: July 2023
// last modification   : July 2023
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

//==================================================================================================
// required libs
//==================================================================================================
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "Cosmos.h"
#include "Distortion_branching_ratios.h"
#include "Scalar-window-functions.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
//
// k-space window function approximations from http://arxiv.org/abs/1304.4596
//
//==================================================================================================
double Window_function_scalar_approx_mu(double k)
{
    return 2.8*0.81*( exp( -pow(k/1360.0, 2)/(1.0+pow(k/260.0, 0.3)+k/340.0) )
                    - exp( -pow(k/32.0, 2) ) );
}

double Window_function_scalar_approx_y(double k)
{
    return 0.5*0.81*exp( -pow(k/32.0, 2) );
}

double Window_function_scalar_approx(double k, string Xsel)
{
    if(Xsel=="y") return Window_function_scalar_approx_y(k);
    else if(Xsel=="mu") return Window_function_scalar_approx_mu(k);
    
    return 0.0;
}

//==================================================================================================
//
// k-space window function from integrals over energy branching ratios
// from http://arxiv.org/abs/1304.4596
//
//==================================================================================================
struct Window_Int_data
{
    double k;
    
    JX_functions_Method_A JX_A;
    JX_functions_Method_B JX_B;
    JX_functions_Method_C JX_C;
    JX_functions_Method_D JX_D;
    JX_functions_Method_PCA JX_PCA;

    Cosmos *cosm=NULL;
    
    string JX_Method, Xsel;
};

//==================================================================================================
double Int_window_scalar_k(double lnz, void *p)
{
    double z=exp(lnz);
    Window_Int_data &D=*(Window_Int_data *)p;

    double H=D.cosm->H(z);
    double k=D.k/const_Mpc, kD=D.cosm->k_D(z);
    double taudot=1.0/D.cosm->t_eg(z); // == Ne sigT c

    double JX=0.0;
    
    if(D.Xsel=="y")
    {
        if(D.JX_Method=="A") JX=D.JX_A.Jy_func(z);
        else if(D.JX_Method=="B") JX=D.JX_B.Jy_func(z);
        else if(D.JX_Method=="C") JX=D.JX_C.Jy_func(z);
        else if(D.JX_Method=="D") JX=D.JX_D.Jy_func(z);
        else if(D.JX_Method=="PCA") JX=D.JX_PCA.Jy_func(z);
        else throw_error("Int_window_scalar_k_y", "Method unknown", 1);
    }
    else if(D.Xsel=="mu")
    {
        if(D.JX_Method=="A") JX=D.JX_A.Jmu_func(z);
        else if(D.JX_Method=="B") JX=D.JX_B.Jmu_func(z);
        else if(D.JX_Method=="C") JX=D.JX_C.Jmu_func(z);
        else if(D.JX_Method=="D") JX=D.JX_D.Jmu_func(z);
        else if(D.JX_Method=="PCA") JX=D.JX_PCA.Jmu_func(z);
        else throw_error("Int_window_scalar_k_mu", "Method unknown", 1);
    }
    else throw_error("Int_window_scalar_k", "Xsel unknown", 1);

    // factor of z^2 because of 1/a and dln z
    double fac=0.81*32.0/45.0*pow(const_cl*z, 2)*k*k/taudot/H*JX;
    
    //double rs=D.cosm->r_s(z), Trans=exp(-2.0*k*k/kD/kD) * 2.0*sin(k*rs)*sin(k*rs);
    double Trans=exp(-2.0*k*k/kD/kD);

    return fac*Trans;
}

double Window_function_scalar(double k, Cosmos &cosm, string Xsel, string JX_Method)
{
    Window_Int_data D;
    
    D.k=k;
    D.cosm=&cosm;
    D.JX_Method=JX_Method;
    D.Xsel=Xsel;

    vector<double> z_limits;
    double norm=1.0;
    
    if(Xsel=="y")
    {
        norm=0.25;
        if(JX_Method=="A") z_limits=D.JX_A.Get_y_range();
        else if(JX_Method=="B") z_limits=D.JX_B.Get_y_range();
        else if(JX_Method=="C") z_limits=D.JX_C.Get_y_range();
        else if(JX_Method=="D") z_limits=D.JX_D.Get_y_range();
        else if(JX_Method=="PCA") z_limits=D.JX_PCA.Get_y_range();
        else throw_error("Window_function_scalar", "Method unknown", 1);
    }
    else if(Xsel=="mu")
    {
        norm=1.401;
        if(JX_Method=="A") z_limits=D.JX_A.Get_mu_range();
        else if(JX_Method=="B") z_limits=D.JX_B.Get_mu_range();
        else if(JX_Method=="C") z_limits=D.JX_C.Get_mu_range();
        else if(JX_Method=="D") z_limits=D.JX_D.Get_mu_range();
        else if(JX_Method=="PCA") z_limits=D.JX_PCA.Get_mu_range();
        else throw_error("Window_function_scalar", "Method unknown", 1);
    }
    else throw_error("Window_function_scalar", "Xsel unknown", 1);

    double a=log(z_limits[0]), b=log(z_limits[1]);
    double epsrel=1.0e-7, epsabs=1.0e-200;
    double r=Integrate_using_Patterson_adaptive(a, b, epsrel, epsabs, Int_window_scalar_k, &D);

    return norm*r;
}

//==================================================================================================
double Window_function_scalar_y(double k, Cosmos &cosm, string JX_Method)
{ return Window_function_scalar(k, cosm, "y", JX_Method); }

double Window_function_scalar_mu(double k, Cosmos &cosm, string JX_Method)
{ return Window_function_scalar(k, cosm, "mu", JX_Method); }

//==================================================================================================
void output_Wk_ymu(string fname, int nk, Cosmos &cosm, string JX_Method)
{
    vector<double> ka;
    init_xarr(0.0001, 1.0e+6, ka, nk, 1, 0);

    ofstream ofile(fname.c_str());
    ofile.precision(10);
    
    for(int ik=0; ik<nk; ik++)
    {
        double k=ka[ik];
        ofile << k << " "
              << Window_function_scalar_y (k, cosm, JX_Method) << " "
              << Window_function_scalar_mu(k, cosm, JX_Method) << " "
              << endl;
    }
    
    ofile.close();
}

//==================================================================================================
//==================================================================================================
