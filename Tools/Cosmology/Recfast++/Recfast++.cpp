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

double tanh_switch(double x, double x0, double sigma)      // simple tanh-switch
{ return (1.0-tanh((x-x0)/sigma))/2.0; }                   // x << x0 --> 1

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
// Solutions assuming well-separated recombination eras
//====================================================================================================================
double SahaBoltz_HeIII(double NHm3, double fHe, double T, const Variables_Fund_Consts &VC_Data)
{
    double c1 = 2.0*RF_PI*RF_mElect*VC_Data.fm/(1.0+RF_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double gHeII = pow(c1, 1.5)*exp(-RF_EionHeII*VC_Data.fT/(RF_kBoltz*T))/NHm3;
    
    return 2.0*fHe*gHeII/( 1.0+fHe+gHeII+sqrt(4.0*fHe*gHeII+pow(1.0+fHe+gHeII, 2)) );
}

double SahaBoltz_HeII(double NHm3, double fHe, double T, const Variables_Fund_Consts &VC_Data)
{
    double c1 = 2.0*RF_PI*RF_mElect*VC_Data.fm/(1.0+RF_me_malp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double gHeI = 4.0*pow(c1, 1.5)*exp(-RF_EionHeI *VC_Data.fT/(RF_kBoltz*T))/NHm3;

    return 2.0*fHe*gHeI/( 1.0+gHeI+sqrt(4.0*fHe*gHeI+pow(1.0+gHeI, 2)) );
}

double SahaBoltz_HII(double NHm3, double fHe, double T, const Variables_Fund_Consts &VC_Data)
{
    double c1 = 2.0*RF_PI*RF_mElect*VC_Data.fm/(1.0+RF_me_mp)*RF_kBoltz*T/(RF_hPlanck*RF_hPlanck);
    double g = pow(c1, 1.5)*exp(-RF_EionHI*VC_Data.fT/(RF_kBoltz*T))/NHm3;

    return 2.0/( 1.0+sqrt(1.0+4.0/(1.0e-300+g)) );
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

void evaluate_Saha_solution(double z, int j, double Xe, RFSolution &RFSol, const Variables_Fund_Consts &VC_Data)
{
    double fHe=f_He();
    
    RFSol.za[j]     = z;
    RFSol.Xe[j]     = max(Xe, 1.0e-10);
    RFSol.TM[j]     = Te_QS(z, RFSol.Xe[j], VC_Data.fC);
    RFSol.XHI[j]    = max(SahaBoltz_HI1s(RFSol.Xe[j], NH(z), RFSol.TM[j], VC_Data), 1.0e-300);
    RFSol.XHII[j]   = max(1.0-RFSol.XHI[j], 1.0e-300);
    RFSol.XHeI[j]   = max(SahaBoltz_HeI1s (RFSol.Xe[j], NH(z), fHe, RFSol.TM[j], VC_Data), 1.0e-300);
    RFSol.XHeII[j]  = max(SahaBoltz_HeII1s(RFSol.Xe[j], NH(z), fHe, RFSol.TM[j], VC_Data), 1.0e-300);
    RFSol.XHeIII[j] = max(fHe-RFSol.XHeI[j]-RFSol.XHeII[j], 1.0e-300);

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

void evaluate_Saha_solution(double z, int j, RFSolution &RFSol, const Variables_Fund_Consts &VC_Data)
{
    evaluate_Saha_solution(z, j, 1.0+2.0*f_He(), RFSol, VC_Data);
    return;
}

}

//====================================================================================================================
// set initial solution for ODE solver from RFSolution
//====================================================================================================================
void set_initial_ODE_sol(double zs, int j, const RFSolution &RFSol, ODE_solver_Solution &Sz)
{
    Sz.z=zs;
    Sz.y[0]=RFSol.XHI[j];   // set initial values
    Sz.y[1]=RFSol.XHeI[j];
    Sz.y[2]=RFSol.XHeII[j];
    Sz.y[3]=RFSol.XHeIII[j];
    Sz.y[4]=RFSol.TM[j];
    Sz.y[5]=t_cos_rad(zs);  // just used internally

    return;
}

//====================================================================================================================
// copy ODE solver solution to RFSolution
//====================================================================================================================
void save_solution(double ze, bool include_CF,
                   const ODE_solver_Solution &Sz,
                   Variables_Fund_Consts &VC_Data,
                   RFSolution &RFSol, int iz)
{
    RFSol.XHI[iz]   = Sz.y[0];
    RFSol.XHeI[iz]  = Sz.y[1];
    RFSol.XHeII[iz] = Sz.y[2];
    RFSol.XHeIII[iz]= Sz.y[3];
    RFSol.TM[iz]    = Sz.y[4];

    RFSol.XHII[iz]  = 1.0-RFSol.XHI[iz];
    RFSol.Xe[iz]    = RFSol.XHII[iz]+RFSol.XHeII[iz]+2.0*RFSol.XHeIII[iz];

    // ensure there is no negative populations
    if(Get_evalode_Vars().reion_model==3)
    {
        if(RFSol.XHI[iz]<=0.0)
        {
            RFSol.XHI[iz]  = 1e-30; //very small value
            RFSol.XHII[iz] = 1.0-RFSol.XHI[iz];
        }
        if(RFSol.XHeI[iz]<=0.0)
        {
            RFSol.XHeI[iz] = 1e-30; //very small value
            double fHe=f_He();
            RFSol.XHeII[iz] = fHe-RFSol.XHeI[iz];
        }

        if(RFSol.XHeIII[iz]<=0.0) RFSol.XHeIII[iz]=1.0e-30;

         RFSol.Xe[iz]    = RFSol.XHII[iz]+RFSol.XHeII[iz]+2.0*RFSol.XHeIII[iz];
    }
    else if(Get_evalode_Vars().reion_model==5 && ze<=100) // should really set this fixing tau
    {
        RFSol.XHII[iz] =min(RFSol.XHII[iz]+RF_Saha::tanh_switch(ze, 10.0, 2.5), 1.0);
        RFSol.Xe  [iz] =RFSol.XHII[iz]+RFSol.XHeII[iz]+2.0*RFSol.XHeIII[iz];
        RFSol.XHI [iz] =max(1.0-RFSol.XHII[iz], 1.0e-30);
    }
   
    if(include_CF==1)
    {
        Set_var_const_scale_factors(ze, VC_Data); // 04.12.16: added JC
        Recombination_correction_factor(ze/VC_Data.fT,
                                        RFSol.Xe[iz], RFSol.XHII[iz],
                                        RFSol.XHeII[iz], RFSol.XHeIII[iz]);
    }

    RFSol.dXHI[iz]   = Sz.dy[0];
    RFSol.dXHII[iz]  =-Sz.dy[0];
    RFSol.dXHeI[iz]  = Sz.dy[1];
    RFSol.dXHeII[iz] = Sz.dy[2];
    RFSol.dXHeIII[iz]= Sz.dy[3];
    RFSol.dTM[iz]    = Sz.dy[4];
    RFSol.dXe[iz]    = RFSol.dXHII[iz]+RFSol.dXHeII[iz]+2.0*RFSol.dXHeIII[iz];

    return;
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
    int neq_RF=6;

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

        Sz.y.resize(neq_RF);
        Sz.dy.resize(neq_RF);

        //================================================================================
        // solve for Xe(z) using XHI, XHeI, XHeII and XHeIII
        //================================================================================
        set_initial_ODE_sol(zs, j, RFSol, Sz);

        ODE_Solver_set_up_solution_and_memory(zs, Sz, fcn_Recfast_pp);
        
        for(i=j+1; i<nz; i++)
        {
            ze=RFSol.za[i];

            ODE_Solver_Solve_history(zs, ze, Sz);
            
            //============================================================================
            // save step
            //============================================================================
            save_solution(ze, Rec.include_CF, Sz, VC_Data, RFSol, i);
            zs=ze;
        }
    }
    
    return 0;
}

//====================================================================================================================
// to start computation with a given initial solution at low z. RFSol should contains the
// points at which the solution should be obtained and the initial values and derivatives
//====================================================================================================================
int Xe_frac_rescaled(const CosmoPars &Cosmo, const RecPars &Rec, RFSolution &RFSol)
{
    //====================================================================================
    // Set the cosmology object and evalode parts
    //====================================================================================
    Set_Cosmology(Cosmo);
    Set_evalode_Vars(Rec);
    int neq_RF=6;

    //====================================================================================
    // allocate memory for data (if needed)
    //====================================================================================
    long int i, j=0, nz=Rec.npts;
    
    if(nz!=(int)RFSol.za.size())
        throw_error_RF("Xe_frac_rescaled", "redshift settings inconsistent", 1);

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
        zs=RFSol.za[j];

        Sz.y.resize(neq_RF);
        Sz.dy.resize(neq_RF);

        //================================================================================
        // solve for Xe(z) using XHI, XHeI, XHeII and XHeIII
        //================================================================================
        set_initial_ODE_sol(zs, j, RFSol, Sz);

        //================================================================================
        // determine rescaling factor
        //================================================================================
        vector<double> fcn_evals(neq_RF, 0.0), ff(neq_RF, 1.0);
        fcn_Recfast_pp(&neq_RF, &zs, &Sz.y[0], &fcn_evals[0]);

        // rescale derivative
        ff[0]=RFSol.dXHI[j]/fcn_evals[0];
        // Helium parts often are switched off...
        ff[1]=RFSol.dXHeI[j]/(1.0e-300+fcn_evals[1]);
        ff[2]=RFSol.dXHeII[j]/(1.0e-300+fcn_evals[2]);
        ff[3]=RFSol.dXHeIII[j]/(1.0e-300+fcn_evals[3]);
        ff[4]=RFSol.dTM[j]/fcn_evals[4];
        set_rescalings(ff);
        
        if(Rec.verbosity>=1)
        {
            cout << " Xe_frac_rescaled:: rescaling factors " << endl;

            for(int k=0; k<neq_RF; k++)
                cout << " var = " << k << " ff = " << ff[k] << endl;
        }
        
        ODE_Solver_set_up_solution_and_memory(zs, Sz, fcn_Recfast_pp_rescaled);

        //================================================================================
        // solve for Xe(z)
        //================================================================================
        for(i=j+1; i<nz; i++)
        {
            ze=RFSol.za[i];

            ODE_Solver_Solve_history(zs, ze, Sz);
            
            //============================================================================
            // save step
            //============================================================================
            save_solution(ze, Rec.include_CF, Sz, VC_Data, RFSol, i);

            zs=ze;
        }
    }
    
    return 0;
}

//====================================================================================================================
// compute ionization history using Saha solutions only
//====================================================================================================================
int Xe_frac_Saha(const CosmoPars &Cosmo, const RecPars &Rec, RFSolution &RFSol)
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
    double fHe=f_He();
    double zc_HeIII=9000.0*2.726/Cosmo.T0;
    double zc_HeII =3500.0*2.726/Cosmo.T0;
    double zc_HII  =2000.0*2.726/Cosmo.T0;
    
    //====================================================================================
    // inclusion of fundamental constants [04.12.16: added JC]
    //====================================================================================
    Variables_Fund_Consts VC_Data=Variables_Fund_Consts();

    //====================================================================================
    // Rescale the pivot redshifts for the different regions of recombination
    // as defined in Variations_constants.Recfast.cpp [added LH]
    //====================================================================================
    Rescale_redshift_switch(zc_HeIII);             // HeIII recombined from ionized states
    Rescale_redshift_switch(zc_HeII );             // HeII  recombined from ionized states
    Rescale_redshift_switch(zc_HII  );             // HII   recombined from ionized states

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
    // start recombination calculation
    //====================================================================================
    z=zend;
    Set_var_const_scale_factors(z, VC_Data);
    RF_Saha::evaluate_Saha_solution(z, j, RFSol, VC_Data);

    if (z > Rec.zend)
    {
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
        // evaluate Saha solution
        //================================================================================
        for(i=j+1; i<nz; i++)
        {
            z=RFSol.za[i];
            Set_var_const_scale_factors(z, VC_Data);

            //============================================================================
            // set Xe according to simple Saha solutions
            //============================================================================
            // HeIII --> HeII recombination
            if(z>=zc_HeII)
                RFSol.Xe[i] = 1.0+fHe+RF_Saha::SahaBoltz_HeIII(NH(z), fHe, TCMB(z), VC_Data);
            // HeII --> HeI recombination
            else if(z>=zc_HII)
                RFSol.Xe[i] = 1.0+RF_Saha::SahaBoltz_HeII(NH(z), fHe, TCMB(z), VC_Data);
            // HII --> HI recombination
            else
                RFSol.Xe[i] = RF_Saha::SahaBoltz_HII(NH(z), fHe, TCMB(z), VC_Data);

            //============================================================================
            // now use solutions relative to continuum to get estimates for all parts
            //============================================================================
            RF_Saha::evaluate_Saha_solution(z, i, RFSol.Xe[i], RFSol, VC_Data);
        }
    }
    
    return 0;
}

//====================================================================================================================
//====================================================================================================================
