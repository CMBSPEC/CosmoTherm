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

#ifndef PS_MODELS_H
#define PS_MODELS_H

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

#include "PS_models.hpp"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// class for power spectra
//==================================================================================================
class Gaussian_curvature_PS
{
protected:

    string model{"None"};
    void Set_model(string M){ model=M; }

public:

    Gaussian_curvature_PS() = default;
    virtual ~Gaussian_curvature_PS() = default;

    string Get_model(){ return model; }
    double P_S(double k){ return 2.0*PI2*Delta_S(k)/pow(k, 3); }
    
    void output_Delta(string path, string tag, double kmin, double kmax, int nk);
    
    virtual double Get_Norm() = 0;
    virtual double Get_kmin(){ return 1.0e-6; }
    virtual double Get_kmax(){ return 1.0e+12; }
    virtual double Delta_S(double k) = 0;
};

//==================================================================================================
class LCDM_PS final : public Gaussian_curvature_PS
{
private:
    
    double k0{0.002}, AS{2.4e-9}, nS{0.96}, nrun{0.0};
    double Delta_LCDM(double k) { return AS*pow(k/k0, nS-1.0+0.5*nrun*log(k/k0)); }

public:
    
    LCDM_PS(){ Set_model("LCDM"); }
    LCDM_PS(double k0, double AS, double nS, double nrun) : k0{k0}, AS{AS}, nS{nS}, nrun{nrun} { Set_model("LCDM"); }
    ~LCDM_PS(){}

    // standard power-law with running
    double Get_Norm() override { return AS; }
    double Delta_S(double k) override { return Delta_LCDM(k); }
};

//==================================================================================================
class M1_PS final : public Gaussian_curvature_PS
{
private:
    
    // M1 = Ap (k/kp)^np-1 exp(-k/kc)
    double kp{1.0e+2}, Ap{1.0e-5}, np{2.0}, kc{1.0e+3};
    double Delta_M1(double k) { return Ap*pow(k/kp, np-1.0) * exp(-k/kc); }

public:
    
    M1_PS(){ Set_model("M1"); }
    M1_PS(double kp, double Ap, double np, double kc) : kp{kp}, Ap{Ap}, np{np}, kc{kc} { Set_model("M1"); }
    ~M1_PS(){}

    // standard power-law with running
    double Get_Norm() override { return Ap; }
    double Get_kmax() override { return kc*20.0; }
    double Delta_S(double k) override { return Delta_M1(k); }
};

//==================================================================================================
class Box_PS final : public Gaussian_curvature_PS
{
private:
    
    double sig{0.025};
    double kmin{1.0e+1}, AB{1.0e-5}, nB{1.0}, kmax{1.0e+4};
    double Delta_Box(double k);

public:
    
    Box_PS(){ Set_model("Box"); }
    Box_PS(double kmin, double AB, double nB, double kmax) : kmin{kmin}, AB{AB}, nB{nB}, kmax{kmax} { Set_model("Box"); }
    ~Box_PS(){}

    // standard power-law with running
    double Get_Norm() override { return AB; }
    double Get_kmin() override { return kmin/(1.0+5.0*sig); }
    double Get_kmax() override { return kmax*(1.0+5.0*sig); }
    double Delta_S(double k) override { return Delta_Box(k); }
};

//==================================================================================================
class NG_PS final : public Gaussian_curvature_PS
{
private:
    
    double kmin, kmax;
    int nk, npol{4};
    vector<double> lka, lDa;
    
    double fNL{1.0};
    double Delta_NG(double k);

public:
    
    NG_PS(){ Set_model("fNL2"); }
    NG_PS(Gaussian_curvature_PS *PS, double fNL=1.0);
    ~NG_PS(){}

    // standard power-law with running
    double Get_Norm() override { return fNL*fNL; }
    double Get_kmin() override { return kmin; }
    double Get_kmax() override { return kmax; }
    double Delta_S(double k) override { return Delta_NG(k); }
};

//==================================================================================================
class Multiple_PS final : public Gaussian_curvature_PS
{
private:
    
    vector<Gaussian_curvature_PS*> PSM;
    double Delta_Multiple(double k);

public:
    
    Multiple_PS(){ Set_model("Multiple"); }
    Multiple_PS(vector<Gaussian_curvature_PS*> PSM);
    ~Multiple_PS(){}

    // standard power-law with running
    double Get_Norm() override { return 1.0; }
    double Get_Norm(int M){ return PSM[M]->Get_Norm(); }
    Gaussian_curvature_PS* Get_PS(int M){ return PSM[M]; }
    double Delta_S(double k) override { return Delta_Multiple(k); }
};

//==================================================================================================
//==================================================================================================
#endif // PS_MODELS_H
