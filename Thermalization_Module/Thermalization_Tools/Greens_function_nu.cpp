//==================================================================================================
//
// Purpose: Greens function approximations and representation from Chluba 2015
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2015
// last modification   : June 2015
//
//==================================================================================================

#include <iostream>
#include <string>
#include <fstream>
#include <cmath>
#include <vector>

#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "Spectral_functions.h"
#include "Greens_function_nu.h"
#include "Cosmos.h"

using namespace std;

//==================================================================================================
//
// various scattering solutions
//
//==================================================================================================
double Dn_CS(double A, double xi, double x, double y)
{
    return A*exp(-pow(log(x/xi)-y, 2)/(4.0*y))/sqrt(FOURPI*y)/pow(x, 3);
}

double Dn_CS_recoil(double A, double xi, double x, double y)
{
    return A*exp(-pow(log(x/xi)-y+log(1.0+xi*y), 2)/(4.0*y))/sqrt(FOURPI*y)/pow(x, 3);
}

double Dn_ZS(double A, double xi, double x, double y)
{
    return A*exp(-pow(log(x/xi)-3.0*y, 2)/(4.0*y))/sqrt(FOURPI*y)/pow(x, 3);
}

double Dn_ZS_recoil(double A, double xi, double x, double y)
{
    return A*exp(-pow(log(x/xi)-3.0*y+log(1.0+xi*y), 2)/(4.0*y))/sqrt(FOURPI*y)/pow(x, 3);
}

double Dn_ZS_recoil(double A, double xi, double x, double y, double alpha, double beta)
{
    return A*exp(-pow(log(x/xi)-alpha*y+log(1.0+xi*y), 2)/(4.0*y/beta))/sqrt(FOURPI*y/beta)/pow(x, 3);
}

double fac_xi_y(double alpha, double beta){ return alpha+1.0/beta; }

//==================================================================================================
//
// Low redshift approximations (a factor (2h/c^2) (kT/h)^4 was taken out)
//
//==================================================================================================
double Greens_low_z(double zi, double xi, double x, double yg, double tauff)
{
    double P_surv=exp(-tauff);
    double G_scat=G31_Int_pl*P_surv*pow(x, 3)*Dn_CS(1.0, xi, x, yg);
    
    double Y=Y_func(x);
    double G_Y=xi*(1.0-exp(2.0*yg)*P_surv)*Y/4.0;
    //double G_Y=xi*(1.0-exp(2.0*yg)/(1.0+xi*yg)*P_surv)*Y/4.0;
    
    return (G_scat+G_Y)*alpha_rho_pl;
    
}

double Greens_low_z_high_freq(double zi, double xi, double x, double yg, double tauff)
{
    double P_surv=exp(-tauff);
    
    // with recoil
    //double alpha=3.0, beta=1.0;
    //double alpha=3.0, beta=1.0+xi*yg;
    //double alpha=3.0/(1.0+0.5*xi*y), beta=1.0+xi*yg;
    //double alpha=3.0/sqrt(1.0+xi*y), beta=1.0+xi*yg;
    
    // with recoil and stimulated scattering
    //double alpha=(1.0+xi/sqrt(1.0+xi))/sqrt(1.0+xi*yg), beta=1.0+xi*yg;
    //double alpha=(1.0+2.0*xi/(1.0+xi))/sqrt(1.0+xi*yg), beta=1.0+xi*yg;
    //double alpha=(1.0+2.0/(1.0+1.0/xi))/sqrt(1.0+xi*yg), beta=1.0+xi*yg/(1.0+1.0/xi);
    //double alpha=(1.0+1.0/(1.0+xi/2.0))/sqrt(1.0+xi*yg), beta=1.0+xi*yg;
    //double alpha=(1.0+2.0/(1.0+1.0/(exp(xi)-1.0)))/sqrt(1.0+xi*yg), beta=1.0+xi*yg;
    //double alpha=(3.0-2.0*exp(-xi))/sqrt(1.0+xi*yg), beta=1.0+xi*yg*(1.0-exp(-xi));
    //double alpha=(3.0-2.0/(1.0+xi+xi*xi/3.0))/sqrt(1.0+xi*yg), beta=1.0+xi*xi*yg/(1.0+xi+xi*xi/3.0);
    
    double alpha=(3.0-2.0*exp(-xi)*(1.0+xi*xi/2.0))/sqrt(1.0+xi*yg), beta=1.0+xi*yg*(1.0-exp(-xi)*(1.0+xi*xi/2.0));
    
    //double alpha=2.0, beta=1.0;
    //double alpha=3.0, beta=1.0;
    //double alpha=(3.0-2.0/(1.0+xi))/sqrt(1.0+xi*yg), beta=1.0+xi*xi*yg/(1.0+xi);
    double G_scat=G31_Int_pl*P_surv*pow(x, 3)*Dn_ZS_recoil(1.0, xi, x, yg, alpha, beta);
    double Y=Y_func(x);
    double fac=fac_xi_y(alpha, beta);
    double G_Y=xi*(1.0-exp(yg*fac)/(1.0+xi*yg)*P_surv)*Y/4.0;
    
    return (G_scat+G_Y)*alpha_rho_pl;
    
}

//==================================================================================================
//==================================================================================================
