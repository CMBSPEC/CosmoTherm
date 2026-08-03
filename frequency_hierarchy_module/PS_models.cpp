//==================================================================================================
//
// class to provide simple power spectrum models
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: July 2026
// last modification   : July 2026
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
#include <omp.h>

//==================================================================================================
// required libs
//==================================================================================================
#include "Definitions.h"
#include "physical_consts.h"
#include "routines.h"
#include "Integration_routines.h"

#include "PS_models.hpp"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// power spectrum handling
//==================================================================================================
void Gaussian_curvature_PS::output_Delta(string path, string tag, double kmin, double kmax, int nk)
{
    string fname=path+"./Delta" + tag + "_" + Get_model() + ".dat";
    ofstream ofile(fname.c_str());
    ofile.precision(16);
    
    vector<double> karr;
    init_xarr(kmin, kmax, karr, nk, 1, 0);
    
    for(int ik=0; ik<(int)karr.size(); ik++)
        ofile << karr[ik] << " " << Delta_S(karr[ik]) << endl;

    ofile.close();
    
    return;
}

//==================================================================================================
double Box_PS::Delta_Box(double k)
{
    return AB*pow(k/kmin, nB-1.0)*(1.0-tanh_switch(k, kmin, kmin*sig))*tanh_switch(k, kmax, kmax*sig);
    //return (k>=kmin && k<=kmax ? AB*pow(k/kmin, nB-1.0) : 0.0);
}

//==================================================================================================
struct k12_integral_info_NG{ double k; Gaussian_curvature_PS *PS; };

double dk2_integral_NG(double k2, void *p)
{
    k12_integral_info_NG &Info =*(k12_integral_info_NG *) p;

    double Del=Info.PS->Delta_S(k2);
    return Del/k2/k2;
}

double k2_integral_NG(double lk1, void *p)
{
    k12_integral_info_NG &Info =*(k12_integral_info_NG *) p;
    double k1=exp(lk1);
    
    double kl=max(Info.PS->Get_kmin(), fabs(Info.k-k1));
    double ku=min(Info.PS->Get_kmax(),      Info.k+k1 );
    if(ku<=kl) return 0.0;
    
    double I2=0.0, epsabs=1.0e-30, epsrel=1.0e-6;

    if(fabs(ku/kl-1.0)<1.0e-5) I2=Info.PS->Delta_S(k1)*(1.0/kl-1.0/ku);
    else I2=Integrate_using_Patterson_adaptive(kl, ku, epsrel, epsabs, dk2_integral_NG, &Info);

    return 0.5*k1*pow(Info.k/k1, 2)*Info.PS->Delta_S(k1)*I2;
}

double k12_integral_NG(double k, Gaussian_curvature_PS *PS)
{
    k12_integral_info_NG Info{k, PS};

    double kl=max(PS->Get_kmin(), 1.0e-6), ku=min(PS->Get_kmax(), 1.0e+12);
    if(ku<=kl) return 1.0e-30;

    double r=0.0, epsabs=1.0e-30, epsrel=1.0e-5;
    
    r=Integrate_gk_GSL(6, log(kl), log(ku), epsrel, epsabs, k2_integral_NG, &Info);
    //r=Integrate_using_Patterson_adaptive(log(kl), log(ku), epsrel, epsabs, k2_integral_NG, &Info);

    return max(1.0e-30, r);
}

NG_PS::NG_PS(Gaussian_curvature_PS *PS, double fNL) : fNL{fNL}
{
    Set_model("fNL2_"+PS->Get_model());
    
    kmin=1.0e-6;
    kmax=2.0*PS->Get_kmax();
    nk=max(20, log10(kmax/kmin)*40);
    init_xarr(log(kmin), log(kmax), lka, nk, 0, 0);
    lDa.resize(nk, 0.0);

    double norm=18.0/25.0*fNL*fNL;
    
    for(int ik=0; ik<nk; ik++)
    {
        double k=exp(lka[ik]);
        lDa[ik]=log(norm*k12_integral_NG(k, PS));
    }
}

double NG_PS::Delta_NG(double k)
{
    if(log(k)<=lka[0] || log(k)>=lka.back()) return 1.0e-30;

    double y, dy;
    int istart=0;
    polint_JC(&lka[0], &lDa[0], nk, log(k), istart, npol, &y, &dy);
    return max(1.0e-30, exp(y));
}

//==================================================================================================
Multiple_PS::Multiple_PS(vector<Gaussian_curvature_PS*> PSM) : Multiple_PS()
{
    this->PSM=PSM;
    model=PSM[0]->Get_model();
    for(int i=1; i<(int)PSM.size(); i++) model+="_"+PSM[i]->Get_model();
}

double Multiple_PS::Delta_Multiple(double k)
{
    double r=0;
    for(int i=0; i<(int)PSM.size(); i++) r+=PSM[i]->Delta_S(k);
    return r;
}

//==================================================================================================
//==================================================================================================
