// An old and unused file. May be revamped and included one day
// TKite 05/08/2021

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
#ifdef OPENMP_ACTIVATED
#include <omp.h>
#endif

//==================================================================================================
// required libs
//==================================================================================================
#include "global_variables.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"
#include "ODE_solver.h"
#include "Cosmos.h"
#include "GW_evolution.h"
#include <gsl/gsl_sf_bessel.h>

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// Global variables
//==================================================================================================
GW_evol* GW_solvers;

bool nu_damp = false;

struct Int_info
{
    double eta;
    double H;
    double taudot, dtau_deta;
    double AT;
    double k0;
    double nT;
    double k, kp, z;
};

double branching_ratio_mu(double z)
{
    if (z<5.0e+4)
        return 0.0;

    return exp(-pow(z/1.98e+6, 2.5));
}

double Th_Theta_2_a(double xi)
{
    double xi2=xi*xi;

    double fac=(1.0+341.0/36.0*xi2+625.0/324.0*xi2*xi2)
              /(1.0+142.0/9.0*xi2+1649.0/81.0*xi2*xi2+2500.0/729.0*xi2*xi2*xi2);

    return fac;
}

double Th_Theta_c(double xi)
{
    double xi2=xi*xi;

    double fac=(1.0+139.0/24.0*xi2+625.0/648.0*xi2*xi2)
              /(1.0+142.0/9.0*xi2+1649.0/81.0*xi2*xi2+2500.0/729.0*xi2*xi2*xi2);

    double phiT=atan(-11.0/6.0*xi *(1.0 + 697.0/99.0*xi2 + 1250.0/891.0*xi2*xi2)
                                  /(1.0 + 197.0/18.0*xi2 + 125.0/54.0  *xi2*xi2));

    double phiE=PI+atan(-13.0/3.0*xi*(1.0 + 121.0/117.0*xi2)/(1.0 - xi2 - 50.0/27.0*xi2*xi2));

    double facET=sqrt(1.0+377.0/36.0*xi2+1847.0/162.0*xi2*xi2+625.0/324.0*xi2*xi2*xi2)
                    /(1.0+142.0/9.0*xi2+1649.0/81.0*xi2*xi2+2500.0/729.0*xi2*xi2*xi2);

    double delta=(xi<=0.7161559 ? phiT-(phiE-PI) : phiT-phiE);

    return 2.0/5.0*(fac-facET*cos(delta));
}

double Th_Theta(double xi)
{
    //double fac=Th_Theta_2_a(xi);

    //double fac=Th_Theta_fit(xi);

    double fac=Th_Theta_2_a(xi)+Th_Theta_c(xi);

    //double xi2=xi*xi;
    //double fac=(1.0+(13.885+(41.566+(46.102+(17.562+0.20264*xi2)*xi2)*xi2)*xi2)*xi2)/
    //               (1.0+(20.524+(85.516+(136.33+(89.67+(19.847+0.22232*xi2)*xi2)*xi2)*xi2)*xi2)*xi2);

    return fac;
}

double Th_func_heat_nu(double eta, double k)
{
/*
    //if (!nu_damp)
    //    return Th_func_heat_0(eta, k);

    double keta=k*eta;
    if(keta>22) return 1.29/2.0;

    double result_array[8];
    gsl_sf_bessel_jl_array(7, keta, &result_array[0]);

    double rval=-keta*result_array[1];
    rval+=0.243807  *(2.0*result_array[2]-keta*result_array[3]);
    rval+=5.28424e-2*(4.0*result_array[4]-keta*result_array[5]);
    rval+=6.13545e-3*(6.0*result_array[6]-keta*result_array[7]);
*/
///*
    double rval;
    
    int thread_num=0;
#ifdef OPENMP_ACTIVATED
    thread_num=omp_get_thread_num();
#endif
    GW_evol* GW_obj = &GW_solvers[thread_num];

    GW_obj->init(cosmos, 2000, k, min(0.1/k, 0.1*eta), eta);
    //GW_obj->init(cosmos, 50000, k);
    GW_obj->verbosity = 0;
    if (nu_damp == true)
    {
        GW_obj->solve_till_convergence();
        rval = eta*GW_obj->hprime_vals[2000-1];
    }
    else
    {
        GW_obj->solve_transfer();
        rval = eta*GW_obj->hprime_vals[2000-1];
    }

    //if (eta < GW_obj->eta_vals[0] || GW_obj->eta_vals[GW_obj->eta_vals.size()-1] < eta)
    //    rval = 0.0;
    //else
    //    rval = eta*calc_spline_JC(log(eta), GW_obj->mem_index_hprime);
//*/
    // [TKITE] Note factor of two!
    return 2.0*pow(rval, 2.0);
}

double GW_window_integrand(double lnz, void *p)
{
    double z=exp(lnz);
    Int_info *D=(Int_info *)p;
    D->H = cosmos.H(z);
    D->taudot = 1.0/cosmos.t_eg(z);
    D->eta = cosmos.eta(z)/const_Mpc;
    D->dtau_deta = cosmos.dtau_deta(z)*const_Mpc;
    //double k=D->k/const_Mpc;

    // [TKITE] Where did the factor of H go?
    double fac=1.4*4.0/45.0*D->H/D->taudot*branching_ratio_mu(z);
    return fac*Th_func_heat_nu(D->eta, D->k)*Th_Theta(D->k/D->dtau_deta);
}

double GW_window(double k, double z_min, double z_max)
{
    Int_info D;
    D.k = k;

    ///*
    int thread_num=0;
#ifdef OPENMP_ACTIVATED
    thread_num=omp_get_thread_num();
#endif
    //GW_evol* GW_obj = &GW_solvers[thread_num];
    //
    //GW_obj->init(cosmos, 500000, k,
    //             min(0.1/k, 0.1*cosmos.eta(z_max)/const_Mpc),
    //             cosmos.eta(z_min)/const_Mpc);
    //GW_obj->init(cosmos, 50000, k);
    //GW_obj->verbosity = 0;
    //if (nu_damp == true)
    //    GW_obj->solve_till_convergence();
    //else
    //    GW_obj->solve_transfer();
    //update_spline_coeffies_JC(GW_obj->mem_index_hprime, GW_obj->log_eta_vals.size(),
    //                          &GW_obj->log_eta_vals[0], &GW_obj->hprime_vals[0],
    //                          "GW_evol::h_prime");
    //*/

    void *p=&D;
    double epsrel=1.0e-6, epsabs=1.0e-300;
    int dump;
    double rval;
    Integrate_using_Chebyshev(log(z_min), log(z_max), -11, 1.0, 1.0,
                              GW_window_integrand,
                              p, &dump, &rval);
    return rval;
    //return Integrate_using_Patterson_adaptive(log(z_min), log(z_max),
    //                                          epsrel, epsabs,
    //                                          GW_window_integrand, p);
}

void generate_GW_window()
{
    //double kl=1.0e-3, km=1.0e+8;
    double kl=1.0e-2, km=1.0e+2;
    double zl=5.0e+4, zm=1.0e+8;
    //int knp=200, kznp=3;
    int knp=1000, kznp=5;
    double zmin = 5.0e+4;
    vector<double> karr(knp);
    init_xarr(kl, km, &karr[0], knp, 1, 0);
    vector<double> zarr(kznp);
    //init_xarr(zl, zm, &zarr[0], kznp, 1, 0);
    zarr[0] = 1.0e8;
    zarr[1] = 1.0e6;
    zarr[2] = 5.0e5;
    zarr[3] = 9.0e4;
    zarr[4] = 6.0e4;

    vector<vector<double> > output_data(knp);

    int nthreads=1, thread_num=0;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<GW_evol> GW_solvers(nthreads);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered schedule(dynamic,1)
#endif
    for(int k=0; k<knp; k++)
    {
        vector<double> temp_vec;
        for(int i=0; i<(int)zarr.size(); i++)
            temp_vec.push_back(GW_window(karr[k], zmin, zarr[i]));
        //temp_vec.push_back(GW_window(karr[k], zmin, 1.0e8));
        output_data[k] = temp_vec;
        if (k%10==0)
            cout << 100*k/knp << "%" << endl;
    }
    delete[] GW_solvers;

    string fname="outputs/new_GW_window.dat";
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    for (int i=0; i<(int)zarr.size(); i++)
    {
        if (i==0)
            ofile << "# k";
        ofile << " z=" << zarr[i];
    }
    ofile << endl;

    for(int k=0; k<knp; k++)
    {
        ofile << karr[k];
        for(int i=0; i<(int)output_data[k].size(); i++) ofile << " " << output_data[k][i];
        ofile << endl;
    }
    ofile.close();
}
