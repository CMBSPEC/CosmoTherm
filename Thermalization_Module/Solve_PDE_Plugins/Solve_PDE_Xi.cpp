//==================================================================================================
//
// To compute corrections to Xe and X1s for hydrogen and helium
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: Feb 2020
// last modification: Feb 2020
//
//==================================================================================================

//==================================================================================================
// structures to safe information
//==================================================================================================
struct Saved_Solution_Info_Xi
{
    int nz, istart, npol;
    vector<double> lgza;
    vector<double> DXea, DXHI1sa, DXHeI1sa, DXHeII1sa, DXHeIIIa; // corrections to Xi
    
    Saved_Solution_Info_Xi() { nz=0; istart=0; npol=3; }
    
    void update_Solution_Info(double z, double DXe, double DXHI1s,
                              double DXHeI1s, double DXHeII1s, double DXHeIII)
    {
        lgza.push_back(log(z));
        DXea.push_back(DXe);
        DXHI1sa.push_back(DXHI1s);
        DXHeI1sa.push_back(DXHeI1s);
        DXHeII1sa.push_back(DXHeII1s);
        DXHeIIIa.push_back(DXHeIII);
        
        nz=DXHeIIIa.size();
        istart=nz-1;
    }

    double interpolate_SSI(double z, vector<double> &ya, bool do_log=0)
    {
        double y, dy;
        polint_JC(&lgza[0], &ya[0], nz, log(z), istart, min(npol, nz-1), &y, &dy);
        return (do_log ? exp(y) : y);
    }

    double Get_DXe(double z){ return interpolate_SSI(z, DXea); }
    double Get_DXHI(double z){ return interpolate_SSI(z, DXHI1sa); }
    double Get_DXHeI(double z){ return interpolate_SSI(z, DXHeI1sa); }
    double Get_DXHeII(double z){ return interpolate_SSI(z, DXHeII1sa); }
    double Get_DXHeIII(double z){ return interpolate_SSI(z, DXHeIIIa); }
};

Saved_Solution_Info_Xi SSI_Xi;

//==================================================================================================
struct Saved_Solution_Info_PDE
{
    int nz, istart, npol;
    vector<double> lgza, Drhoa, Tga;
    vector<double> dXHI1s_dza, dXHeI1s_dza, dXHeII1s_dza;
    
    Saved_Solution_Info_PDE() { nz=0; istart=0; npol=3; }
    
    void update_Solution_Info(double z, double Drho, double Tg,
                              double dXHI1s_dz, double dXHeI1s_dz, double dXHeII1s_dz)
    {
        lgza.push_back(log(z));
        Drhoa.push_back(Drho);
        Tga.push_back(log(Tg));
        dXHI1s_dza.push_back(dXHI1s_dz);
        dXHeI1s_dza.push_back(dXHeI1s_dz);
        dXHeII1s_dza.push_back(dXHeII1s_dz);

        nz=dXHeII1s_dza.size();
        istart=nz-1;
    }
    
    double interpolate_SSI(double z, vector<double> &ya, bool do_log=0)
    {
        double y, dy;
        polint_JC(&lgza[0], &ya[0], nz, log(z), istart, min(npol, nz-1), &y, &dy);
        return (do_log ? exp(y) : y);
    }
    
    double Get_Drho(double z){ return interpolate_SSI(z, Drhoa); }
    double Get_Tg(double z){ return interpolate_SSI(z, Tga, 1); }
    double Get_DRHI(double z){ return interpolate_SSI(z, dXHI1s_dza); }
    double Get_DRHeI(double z){ return interpolate_SSI(z, dXHeI1s_dza); }
    double Get_DRHeII(double z){ return interpolate_SSI(z, dXHeII1s_dza); }
};

Saved_Solution_Info_PDE SSI_PDE;

//==================================================================================================
struct define_ODE_Xi_Info
{
    Cosmos *cosm;
    bool include_collisions;
    bool include_Lyc_absorption;

    // background solutions
    double z;
    double NH, dt_dz, Te;
    double Xe, XHI, XHeI, XHeII, XHeIII;
    
    define_ODE_Xi_Info() { cosm=NULL; include_collisions=include_Lyc_absorption=0; }
    
    void update_background(double zv)
    {
        z=zv;
        NH    =cosm->NH(z);
        dt_dz =cosm->dt_dz(z);
        Te    =cosm->Te(z);
        XHI   =cosm->X1s(z);
        XHeI  =cosm->XHeI1s(z);
        XHeII =cosm->XHeII1s(z);
        XHeIII=cosm->fHe()-XHeI-XHeII;
        Xe    =1.0-XHI+XHeII+2.0*XHeIII;
    }

    void init(Cosmos &cosmv, double z, bool colls, bool Lyc)
    {
        cosm=&cosmv;
        include_collisions=colls;
        include_Lyc_absorption=Lyc;
        this->update_background(z);
    }
};

define_ODE_Xi_Info dODE_Xi;

//==================================================================================================
#include "evalode.Recfast.h"
#include "Collisional_cross_sections.h"

namespace add_Lyc_absorption_functions // defined in 'define_PDE_Ly_continuua.cpp'
{
    double gHI1s_eq(double T);
    double gHeI1s_eq(double T);
    double gHeII1s_eq(double T);
    double nu_ion_Lyc_HI();
    double nu_ion_Lyc_HeI();
    double nu_ion_Lyc_HeII();
    double sigma_Lyc_HI_nuc();
    double sigma_Lyc_HeI_nuc();
    double sigma_Lyc_HeII_nuc();
}

using namespace add_Lyc_absorption_functions;

void add_1s_collisions(double z, double NH, double dt_dz,
                       double Ne, double Np, double Te,
                       double NHI1s, double NHeI1s, double NHeII1s, double NHeIII,
                       double dfXi_coll[])
{
    throw_error("add_1s_collisions v2", "not checked right now", 2);
    double NHI1s_eq =Ne*Np*gHI1s_eq(Te);
    double NHeI1s_eq=Ne*NHeII1s*gHeI1s_eq(Te), NHeII1s_eq=Ne*NHeIII*gHeII1s_eq(Te);

    // collisional ionization
    double CicHI  =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HI()  , Te, sigma_Lyc_HI_nuc()  );
    double CicHeI =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HeI() , Te, sigma_Lyc_HeI_nuc() );
    double CicHeII=Cic_exp_Mihalas_HeII  (Ne, nu_ion_Lyc_HeII(), Te, sigma_Lyc_HeII_nuc());

    double xec, DR;
    
    xec=const_h_kb*nu_ion_Lyc_HI()/Te;
    DR= CicHI  * (NHI1s_eq  -NHI1s  *exp(-xec)) * dt_dz;
    dfXi_coll[0]+=DR/NH;
        
    xec=const_h_kb*nu_ion_Lyc_HeI()/Te;
    DR= CicHeI * (NHeI1s_eq -NHeI1s *exp(-xec)) * dt_dz;
    dfXi_coll[1]+=DR/NH;
    dfXi_coll[2]-=DR/NH;

    xec=const_h_kb*nu_ion_Lyc_HeII()/Te;
    DR= CicHeII* (NHeII1s_eq-NHeII1s*exp(-xec)) * dt_dz;
    dfXi_coll[2]+=DR/NH;

    return;
}

//==================================================================================================
void define_ODE_Xi_Recfast(double z, double XHI, double XHeI, double XHeII, double XHeIII,
                           double Te, double f_Xi[])
{
    static double yval[5], fvec[5];

    yval[0]=XHI; yval[1]=XHeI; yval[2]=XHeII; yval[3]=Te; yval[4]=0.0;
    for(int k=0; k<5; k++) fvec[k]=0.0;

    // usual Recfast terms
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvec, 5, Get_derived_def_PDE().RF_Settings); 
    
    for(int k=0; k<3; k++) f_Xi[k]=fvec[k];

    return;
}

//==================================================================================================
void define_ODE_Xi_colls(double z, double XHI, double XHeI, double XHeII, double XHeIII,
                         double Te, double f_Xi[])
{
    double NH=dODE_Xi.NH, dt_dz=dODE_Xi.dt_dz;
    double NHI1s=XHI*NH, NHeI1s=XHeI*NH, NHeII1s=XHeII*NH, NHeIII=XHeIII*NH;
    double Np=NH-NHI1s, Ne=Np+NHeII1s+2.0*NHeIII;

    add_1s_collisions(z, NH, dt_dz, Ne, Np, Te, NHI1s, NHeI1s, NHeII1s, NHeIII, &f_Xi[0]);
        
    return;
}

//==================================================================================================
void fcn_ODE_Xi(int *neq, double *z, double *y, double *f, int col)
{
    double DXHI=y[0], DXHeI=y[1], DXHeII=y[2];
    static double f0[3];
    
    if(col==-1)
    {
        dODE_Xi.update_background(*z);
        double Drho=SSI_PDE.Get_Drho(*z);
        double Tg=SSI_PDE.Get_Tg(*z), Te=(1.0+Drho)*Tg;
        
        //------------------------------------------------------------------------------------------
        // compute f for background solution
        //------------------------------------------------------------------------------------------
        define_ODE_Xi_Recfast(*z, dODE_Xi.XHI, dODE_Xi.XHeI, dODE_Xi.XHeII,
                              dODE_Xi.XHeIII, Te, f0);

        //------------------------------------------------------------------------------------------
        // compute f for corrected solution
        //------------------------------------------------------------------------------------------
        define_ODE_Xi_Recfast(*z, dODE_Xi.XHI+DXHI,
                              dODE_Xi.XHeI+DXHeI, dODE_Xi.XHeII+DXHeII,
                              dODE_Xi.XHeIII-DXHeI-DXHeII, Te, f);
        
//        if(dODE_Xi.include_collisions>0)
//            define_ODE_Xi_colls(*z, dODE_Xi.XHI+DXHI,
//                                dODE_Xi.XHeI+DXHeI, dODE_Xi.XHeII+DXHeII,
//                                dODE_Xi.XHeIII-DXHeI-DXHeII, Te, f);

//        if(dODE_Xi.include_Lyc_absorption)
//        {
//            f[0]+=-SSI_PDE.Get_DRHI(*z)*(1.0+DXHI/dODE_Xi.XHI);
//            f[1]+=-SSI_PDE.Get_DRHeI(*z);
//            f[2]+=-SSI_PDE.Get_DRHeII(*z);
//        }
        
        //------------------------------------------------------------------------------------------
        // return difference
        //------------------------------------------------------------------------------------------
        for(int k=0; k<3; k++) f[k]=f[k]-f0[k];
        
        //f[2]=0.0;
        //f[0]=f[1]=0.0;
        //f[1]=f[2]=0.0;
    }
    else throw_error("fcn_ODE_Xi", "jacobian not set up", 1);

    return;
}

void fcn_ODE_Xi_Recfast(int *neq, double *z, double *y, double *f, int col)
{
    double XHI=y[0], XHeI=y[1], XHeII=y[2];
    
    if(col==-1)
    {
        //------------------------------------------------------------------------------------------
        // compute f for background solution
        //------------------------------------------------------------------------------------------
        dODE_Xi.update_background(*z);
        
        //------------------------------------------------------------------------------------------
        // compute f for corrected solution
        //------------------------------------------------------------------------------------------
        double Drho=SSI_PDE.Get_Drho(*z);
        double Tg=SSI_PDE.Get_Tg(*z), Te=(1.0+Drho)*Tg;
        double fHe=dODE_Xi.cosm->fHe();
        
        define_ODE_Xi_Recfast(*z, XHI, XHeI, XHeII, fHe-XHeI-XHeII, Te, f);
        
        if(dODE_Xi.include_collisions>0)
            define_ODE_Xi_colls(*z, XHI, XHeI, XHeII, fHe-XHeI-XHeII, Te, f);

        if(dODE_Xi.include_Lyc_absorption)
        {
            f[0]+=SSI_PDE.Get_DRHI(*z);
            f[1]+=SSI_PDE.Get_DRHeI(*z);
            f[2]+=SSI_PDE.Get_DRHeII(*z);
        }
    }
    else throw_error("fcn_ODE_Xi_Recfast", "jacobian not set up", 1);

    return;
}

//==================================================================================================
ODE_solver_Solution Sz_Xi;
ODE_solver_accuracies tols_Xi;
ODE_Solver_data ODE_SI_Xi;
ofstream ofile_Xi;

void evolve_Xi(double zin, double zout, ofstream &ofile)
{
    int neq=3;
    
    if(SSI_Xi.nz==0)
    {
        Sz_Xi.allocate_memory(neq);
        tols_Xi.allocate_memory(neq);
        dODE_Xi.update_background(zin);

        double Drho=SSI_PDE.Get_Drho(zin);
        double Tg=SSI_PDE.Get_Tg(zin), Te=(1.0+Drho)*Tg;

        Sz_Xi.z=zin;
        Sz_Xi.y[0]=dODE_Xi.cosm->SahaBoltz_HI1s(Te)  -dODE_Xi.XHI;
        Sz_Xi.y[1]=dODE_Xi.cosm->SahaBoltz_HeI1s(Te) -dODE_Xi.XHeI;
        Sz_Xi.y[2]=dODE_Xi.cosm->SahaBoltz_HeII1s(Te)-dODE_Xi.XHeII;

        for(int k=0; k<neq; k++){ tols_Xi.rel[k]=1.0e-6; tols_Xi.abs[k]=1.0e-30; }
        
        ODE_Solver_set_up_solution_and_memory(Sz_Xi, tols_Xi, ODE_SI_Xi, fcn_ODE_Xi, 1);
    }

    //================================================================================
    // do time-step
    //================================================================================
    ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, 0.0001*zin, Sz_Xi, ODE_SI_Xi);

    //================================================================================
    // save info
    //================================================================================
    double DXHI1s  =Sz_Xi.y[0];
    double DXHeI1s =Sz_Xi.y[1];
    double DXHeII1s=Sz_Xi.y[2];
    double DXHeIII =-DXHeI1s-DXHeII1s;
    double DXe=-DXHI1s+DXHeII1s+2.0*DXHeIII;
    
    SSI_Xi.update_Solution_Info(zout, DXe, DXHI1s, DXHeI1s, DXHeII1s, DXHeIII);
    dODE_Xi.update_background(zout);
    
    double Drho=SSI_PDE.Get_Drho(zout);

    cout << " A "
         << zin << " " << zout << " " << dODE_Xi.Xe << " " << DXe << " " << dODE_Xi.XHI << " " << DXHI1s << endl;
    
    fcn_ODE_Xi(&neq, &zout, &Sz_Xi.y[0], &Sz_Xi.dy[0], -1);
    
//    ofile << zout << " " << dODE_Xi.Xe << " " << dODE_Xi.XHI
//                  << " " << dODE_Xi.XHeI << " " << dODE_Xi.XHeII
//                  << " " << dODE_Xi.XHeIII << " " << Drho
//                  << " " << SSI_PDE.Get_DRHI(zout) << " " << SSI_PDE.Get_DRHeI(zout)
//                  << endl;
    ofile << zout << " " << dODE_Xi.Xe+DXe << " " << dODE_Xi.XHI+DXHI1s
                  << " " << dODE_Xi.XHeI+DXHeI1s << " " << dODE_Xi.XHeII+DXHeII1s
                  << " " << dODE_Xi.XHeIII+DXHeIII << " " << Drho
                  << " " << SSI_PDE.Get_DRHI(zout) << " " << SSI_PDE.Get_DRHeI(zout)
                  << " " << Sz_Xi.dy[0] << " " << Sz_Xi.dy[1] << " " << Sz_Xi.dy[2]
                  << endl;

    return;
}

void evolve_Xi_Recfast(double zin, double zout, ofstream &ofile)
{
    int neq=3;
    
    if(SSI_Xi.nz==0)
    {
        Sz_Xi.allocate_memory(neq);
        tols_Xi.allocate_memory(neq);
        dODE_Xi.update_background(zin);

        double Drho=SSI_PDE.Get_Drho(zin);
        double Tg=SSI_PDE.Get_Tg(zin), Te=(1.0+Drho)*Tg;

        Sz_Xi.z=zin;
        Sz_Xi.y[0]=dODE_Xi.cosm->SahaBoltz_HI1s(Te);
        Sz_Xi.y[1]=dODE_Xi.cosm->SahaBoltz_HeI1s(Te);
        Sz_Xi.y[2]=dODE_Xi.cosm->SahaBoltz_HeII1s(Te);

        for(int k=0; k<neq; k++){ tols_Xi.rel[k]=1.0e-8; tols_Xi.abs[k]=1.0e-20; }
        
        ODE_Solver_set_up_solution_and_memory(Sz_Xi, tols_Xi, ODE_SI_Xi, fcn_ODE_Xi_Recfast, 1);
    }

    //================================================================================
    // do time-step
    //================================================================================
    ODE_Solver_Solve_history(zin, zout, 1.0e-8*zin, 0.001*zin, Sz_Xi, ODE_SI_Xi);

    //================================================================================
    // save info
    //================================================================================
    dODE_Xi.update_background(zout);
    double Drho=SSI_PDE.Get_Drho(zout);

    cout << " evolve_Xi_Recfast : " << zin << " " << zout << " " << Sz_Xi.y[0] << endl;
    
    double Xp=1.0-Sz_Xi.y[0];
    double XHeIII=dODE_Xi.cosm->fHe()-Sz_Xi.y[1]-Sz_Xi.y[2];
    double Xe=Xp+Sz_Xi.y[2]+2.0*XHeIII;
    
    ofile << zout << " " << Sz_Xi.y[0] << " " << Xp
                  << " " << Sz_Xi.y[1] << " " << Sz_Xi.y[2] << " " << XHeIII
                  << " " << Xe << " " << Drho << endl;

    SSI_Xi.update_Solution_Info(zout, Xe-dODE_Xi.Xe, Sz_Xi.y[0]-dODE_Xi.XHI,
                                Sz_Xi.y[1]-dODE_Xi.XHeI, Sz_Xi.y[2]-dODE_Xi.XHeII,
                                XHeIII-dODE_Xi.XHeIII);

    return;
}

//==================================================================================================
//==================================================================================================
