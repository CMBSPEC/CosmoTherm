//====================================================================================================================
// Author: Jens Chluba & Luke Hart
// First implementation: Oct 2010
// CITA, University of Toronto
// All rights reserved.
//====================================================================================================================
// 03.03.2020: fixed Saha solution with correct reduced mass
// 20.05.2018: all recombination settings are now centrally controlled (JC)
// 23.04.2018: added structures to controll all the parameters and data passed on
// 21.02.2018: added cosmic time setup for internal use and decaying particles
// 10.01.2018: compute better high-z Te solution (JC)
// 03.04.2017: added switches using Saha and changed redshift grid (JC)
// 04.01.2017: added new routines for separate H and HeI correction functions (LH)
// 05.12.2016: added dependence of Saha_HeIII on fundamental constants

//====================================================================================================================
//
// Main Recfast++ header with all required function to access recombination problem as standalone code or from
// CosmoRec. the solution to the RECFAST ODE-system is computed. Different driver routines are provided.
//
//--------------------------------------------------------------------------------------------------------------------
// important note: all free particle fractions are relative to the number oh hydrogen
// nuclei. I.e. xe=ne/nH, xp=np/nH etc.
//====================================================================================================================

#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>

#include "Recfast++.h"
#include "cosmology.Recfast.h"
#include "evalode.Recfast.h"
#include "Rec_corrs_CT.Recfast.h"
#include "Variation_constants.Recfast.h"    // 04.12.16: added JC
#include "ODE_solver.Recfast.h"

using namespace std;
using namespace Recfastpp_Cosmology;        // defined in cosmology.Recfast.h

//====================================================================================================================
// simple error message
//====================================================================================================================
void throw_error_RF(string funcname, string message, int k)
{
    cerr << " " << funcname << " : " << message << endl;
    exit(k);
}

//====================================================================================================================
// Saha solutions
//====================================================================================================================
namespace RF_Saha {

double SahaBoltz_HeII1s(double Xe, double NHm3, double fHe, double T, const Variables_Fund_Consts &VC_Data)
{
    double c1 = 2.0*RF_PI*RF_mElect*VC_Data.fm/(1.0+RF_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double gHeI  = 4.0*pow(c1, 1.5)*exp(-RF_EionHeI *VC_Data.fT/(RF_kBoltz*T))/NHm3;
    double gHeII =     pow(c1, 1.5)*exp(-RF_EionHeII*VC_Data.fT/(RF_kBoltz*T))/NHm3;
    double XHeI1s=fHe*gHeI*Xe/(gHeI*(Xe+gHeII)+Xe*Xe);
    
    return XHeI1s;
}

double SahaBoltz_HeI1s(double Xe, double NHm3, double fHe, double T, const Variables_Fund_Consts &VC_Data)
{
    double c1 = 2.0*RF_PI*RF_mElect*VC_Data.fm/(1.0+RF_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double gHeI  = 4.0*pow(c1, 1.5)*exp(-RF_EionHeI *VC_Data.fT/(RF_kBoltz*T))/NHm3;
    double gHeII =     pow(c1, 1.5)*exp(-RF_EionHeII*VC_Data.fT/(RF_kBoltz*T))/NHm3;
    double XHeI1s=fHe*Xe*Xe/(gHeI*(Xe+gHeII)+Xe*Xe);
    
    return XHeI1s;
}

double SahaBoltz_HI1s(double Xe, double NHm3, double T, const Variables_Fund_Consts &VC_Data)
{
    double c1 = 2.0*RF_PI*RF_mElect*VC_Data.fm/(1.0+RF_me_mp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double g = pow(c1, 1.5)*exp(-RF_EionHI*VC_Data.fT/(RF_kBoltz*T))/NHm3;
    double X1s=Xe/(Xe+g);
    
    return X1s;
}

//====================================================================================================================
// compute quasi-stationary Te temperature (with sigT rescaling...)
//====================================================================================================================
double Te_QS(double z, double Xe, double fC=1.0)
{
    double TR=TCMB(z), Hz=H_z(z);
    double Comp=8.0*RF_sigmaT*RF_aRad*pow(TR, 4)/(3.0*Hz*RF_mElect*RF_cLight);
    double kappa_cool=Comp*fC*Xe/(1.0+Xe+f_He());
    return TR*(1.0-1.0/(1.0+kappa_cool));
}

void evaluate_Saha_solution(double z, int j, RFSolution &RFSol, const Variables_Fund_Consts &VC_Data)
{
    double fHe=f_He();
    
    RFSol.za[j]     = z;
    RFSol.Xe[j]     = 1.0+2.0*fHe;
    RFSol.TM[j]     = Te_QS(z, RFSol.Xe[j], VC_Data.fC);
    RFSol.XHI[j]    = SahaBoltz_HI1s(RFSol.Xe[j], NH(z), RFSol.TM[j], VC_Data);
    RFSol.XHII[j]   = 1.0-RFSol.XHI[j];
    RFSol.XHeI[j]   = SahaBoltz_HeI1s (RFSol.Xe[j], NH(z), fHe, RFSol.TM[j], VC_Data);
    RFSol.XHeII[j]  = SahaBoltz_HeII1s(RFSol.Xe[j], NH(z), fHe, RFSol.TM[j], VC_Data);
    RFSol.XHeIII[j] = fHe-RFSol.XHeI[j]-RFSol.XHeII[j];

    static double y[6]={RFSol.XHI[j], RFSol.XHeI[j], RFSol.XHeII[j], RFSol.XHeIII[j], RFSol.TM[j], 0.0}, f[6];
    evaluate_Recfast_System(z, y, f, 6);
    
    RFSol.dXHI[j]    =  f[0];
    RFSol.dXHII[j]   = -f[0];
    RFSol.dXHeI[j]   =  f[1];
    RFSol.dXHeII[j]  =  f[2];
    RFSol.dXHeIII[j] =  f[3];
    RFSol.dXe[j]     = -f[0]+f[2]+2.0*f[3];
    RFSol.dTM[j]     =  f[4];
    
    return;
}

}

//====================================================================================================================
// compute ionization history like in Recfast-module
//====================================================================================================================
int Xe_frac(const CosmoPars &Cosmo, const RecPars &Rec, RFSolution &RFSol)
{
    //====================================================================================
    // Set the cosmology object and evalode parts
    //====================================================================================
    Set_Cosmology(Cosmo);
    Set_evalode_Vars(Rec);

    long int j=0, nz=Rec.npts;
    if(RFSol.Get_nz()!=nz) RFSol.init(nz);
    int n_low_res=100;
    
    //====================================================================================
    // setting for quasi-constant parts and recombination parts
    //====================================================================================
    double zc_HeIII=9000.0*2.726/Cosmo.T0;
    
    //====================================================================================
    // inclusion of fundamental constants [04.12.16: added JC]
    //====================================================================================
    Variables_Fund_Consts VC_Data=Variables_Fund_Consts();

    //====================================================================================
    // Rescale the pivot redshifts for the different regions of recombination
    // as defined in Variations_constants.Recfast.cpp [added LH]
    //====================================================================================
    Rescale_redshift_switch(zc_HeIII);             // HeIII recombined from ionized states
    
    //====================================================================================
    // above zc_HeIII everything is completely ionized
    //====================================================================================
    double z=Rec.zstart, zend=max(zc_HeIII, Rec.zend), Dz=(z-zend)/n_low_res;
    if (z > zc_HeIII && z > zend)
    {
        for (j=0; z>=zend+Dz; z-=Dz, j++)
        {
            Set_var_const_scale_factors(z, VC_Data);
            RF_Saha::evaluate_Saha_solution(z, j, RFSol, VC_Data);
        }
    }

    //====================================================================================
    // reading recombination correction as given by Chluba & Thomas 2010
    //====================================================================================
    if(Rec.include_CF==1) read_recombination_correction(Rec.verbosity);
    
    //====================================================================================
    // start recombination calculation
    //====================================================================================
    z=zend;
    Set_var_const_scale_factors(z, VC_Data);
    RF_Saha::evaluate_Saha_solution(z, j, RFSol, VC_Data);

    if (z > Rec.zend)
    {
        double zs, ze;
        
        //================================================================================
        // initialise zarr (linear in z until reionization and log after)
        //================================================================================
        double Dz=(z-Rec.zend)/(double)(nz-j-1);
        long int i;
        // standard part
        for(RFSol.za[j]=z, i=j+1; i<nz && RFSol.za[i-1]>800.0; i++) RFSol.za[i]=RFSol.za[i-1]-Dz;
        // reionization
        double zfac=exp(log(RFSol.za[i-1]/max(Rec.zend, 1.0e-2))/(double)(nz-i));
        for(; i<nz && RFSol.za[i-1]>Rec.zend; i++) RFSol.za[i]=RFSol.za[i-1]/zfac;
        // last redshift point
        RFSol.za[nz-1]=max(0.0, Rec.zend);
        
        //================================================================================
        // Set starting solution. Everything is ionized, 
        // and the matter temperature = the radiation temperature           
        // 0 == xHI
        // 1 == xHeI  = nHeI /nH
        // 2 == xHeII = nHeII/nH
        // 3 == xHeIII= nHeIII/nH
        // 4 == TM (matter temperature)
        // 5 == t(z) total cosmic time
        //================================================================================
        
        //================================================================================
        // set up Solution memory for ODE-solver
        //================================================================================
        ODE_solver_Solution Sz;
        zs=RFSol.za[j];

        Sz.z=zs;
        Sz.y.resize(6);
        Sz.dy.resize(6);

        //================================================================================
        // solve for Xe(z) using XHI, XHeI, XHeII and XHeIII
        //================================================================================
        Sz.y[0]=RFSol.XHI[j];   // set initial values
        Sz.y[1]=RFSol.XHeI[j];
        Sz.y[2]=RFSol.XHeII[j];
        Sz.y[3]=RFSol.XHeIII[j];
        Sz.y[4]=RFSol.TM[j];
        Sz.y[5]=t_cos_rad(zs);  // just used internally

        ODE_Solver_set_up_solution_and_memory(zs, Sz, fcn);
        
        for(i=j+1; i<nz; i++)
        {
            ze=RFSol.za[i];

            ODE_Solver_Solve_history(zs, ze, Sz);
            
            //============================================================================
            // save step
            //============================================================================
            zs=ze;
            RFSol.XHI[i]   = Sz.y[0];
            RFSol.XHeI[i]  = Sz.y[1];
            RFSol.XHeII[i] = Sz.y[2];
            RFSol.XHeIII[i]= Sz.y[3];
            RFSol.TM[i]    = Sz.y[4];
            
            RFSol.XHII[i]  = 1.0-RFSol.XHI[i];
            RFSol.Xe[i]    = RFSol.XHII[i]+RFSol.XHeII[i]+2.0*RFSol.XHeIII[i];
            
            if(Rec.include_CF==1)
            {
                Set_var_const_scale_factors(ze, VC_Data); // 04.12.16: added JC
                Recombination_correction_factor(ze/VC_Data.fT,
                                                RFSol.Xe[i], RFSol.XHII[i],
                                                RFSol.XHeII[i], RFSol.XHeIII[i]);
            }

            RFSol.dXHI[i]   = Sz.dy[0];
            RFSol.dXHII[i]  =-Sz.dy[0];
            RFSol.dXHeI[i]  = Sz.dy[1];
            RFSol.dXHeII[i] = Sz.dy[2];
            RFSol.dXHeIII[i]=-Sz.dy[3];
            RFSol.dTM[i]    = Sz.dy[4];
            RFSol.dXe[i]    = RFSol.dXHII[i]+RFSol.dXHeII[i]+2.0*RFSol.dXHeIII[i];
        }
    }
    
    return 0;
}

//====================================================================================================================
// to start computation with a given initial solution at low z
// zarr contains the points at which the solution should be obtained
// rescaling of f_Xe from initial condition is used; For this dXei is needed
//====================================================================================================================
int Xe_frac_rescaled(const CosmoPars &Cosmo, const RecPars &Rec, const vector<double> &zarr,
                     vector<double> &Xe_H, vector<double> &Xe_He, vector<double> &Xe,
                     vector<double> &TM,
                     double Xe_Hi, double Xe_Hei, double Xei, double TMi, double dXei)
{
    cerr << " This function needs fixing! " << endl; exit(1);

    //====================================================================================
    // Set the cosmology object and evalode parts
    //====================================================================================
    Set_Cosmology(Cosmo);
    Set_evalode_Vars(Rec);

    //====================================================================================
    // allocate memory for data (if needed)
    //====================================================================================
    long int i, j=0, nz=Rec.npts;
    
    if(nz!=(int)zarr.size())
        throw_error_RF("Xe_frac_rescaled", "redshift settings inconsistent", 1);
    
    if(nz!=(int)Xe_H.size()) Xe_H.resize(nz);
    if(nz!=(int)Xe_He.size()) Xe_He.resize(nz);
    if(nz!=(int)Xe.size()) Xe.resize(nz);
    if(nz!=(int)TM.size()) TM.resize(nz);
    
    //====================================================================================
    // Set in starting values
    //====================================================================================
    Xe_H[j] = Xe_Hi;
    Xe_He[j]= Xe_Hei;
    TM[j]   = TMi;
    Xe[j]   = Xei;
    
    //====================================================================================
    // inclusion of fundamental constants [04.12.16: added JC]
    //====================================================================================
    Variables_Fund_Consts VC_Data=Variables_Fund_Consts();

    //====================================================================================
    // reading recombination correction as given by Chluba & Thomas 2010
    //====================================================================================
    if(Rec.include_CF==1) read_recombination_correction(Rec.verbosity);
        
    //====================================================================================
    // everything starts with HeI recombination
    //====================================================================================
    if (Rec.zstart > Rec.zend)
    {
        double zs, ze;
        
        //================================================================================
        // set up Solution memory for ODE-solver
        //================================================================================
        ODE_solver_Solution Sz;
        zs=zarr[j];
        //
        Sz.z=zs;
        Sz.y.resize(4);
        Sz.y[0]=Xe_He[j];
        Sz.y[1]=Xe_H[j];
        Sz.y[2]=TM[j];
        Sz.y[3]=t_cos_rad(zs);  // just used internally
        //
        Sz.dy.resize(4);
        ODE_Solver_set_up_solution_and_memory(zs, Sz, fcn_rescaled);        
        
        //================================================================================
        // determine rescaling factor
        //================================================================================
        double fcn_Xe[4];
        int neq=4;
        fcn(&neq, &zs, &Sz.y[0], fcn_Xe);
        double ff=dXei/fcn_Xe[1];
        set_rescaling(ff);
        
        if(Rec.verbosity>=1) cout << " Xe_frac:: rescale factor= " << ff << endl;
        
        //================================================================================
        // solve for Xe(z)
        //================================================================================
        for(i=j+1; i<nz; i++)
        {
            ze=zarr[i];

            ODE_Solver_Solve_history(zs, ze, Sz);
            
            //============================================================================
            // save step
            //============================================================================
            zs=ze;
            Xe_He[i]= Sz.y[0];
            Xe_H[i] = Sz.y[1];
            TM[i]   = Sz.y[2];
            Xe[i]   = Xe_H[i]+Xe_He[i];
            Xe[i]   = Xe_H[i]+Xe_He[i];
            if(Rec.include_CF==1)
            {
                Set_var_const_scale_factors(ze, VC_Data); // 04.12.16: added JC
                // TODO: check
                Recombination_correction_factor(ze/VC_Data.fT, Xe[i], Xe_H[i], Xe_He[i], Xe_He[i]);
            }
        }
    }
    
    return 0;
}

//====================================================================================================================
//====================================================================================================================
