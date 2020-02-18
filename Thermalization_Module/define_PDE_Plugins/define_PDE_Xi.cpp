//==================================================================================================
//
// terms related to HI, HeI and HeII
//
//==================================================================================================
#include "evalode.Recfast.h"

//==================================================================================================
void evaluate_all_Xi_parts(double z, double XHI, double XHeI, double XHeII, double Te,
                           double frho_Xi[], bool verbose=0)
{
    static double yval[5], fvec[5];

    yval[0]=XHI; yval[1]=XHeI; yval[2]=XHeII; yval[3]=Te; yval[4]=0.0;
    for(int k=0; k<5; k++) fvec[k]=0.0;

    // usual Recfast terms
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvec, 5);
    
    frho_Xi[1]+=fvec[0];
    frho_Xi[2]+=fvec[1];
    frho_Xi[3]+=fvec[2];

    // add Ly-c net rates
    frho_Xi[1]+=define_PDE::Get_dXHI1s_dz_phot();
    frho_Xi[2]+=define_PDE::Get_dXHeI1s_dz_phot();
    frho_Xi[3]+=define_PDE::Get_dXHeII1s_dz_phot();
    
    // add collisional ionization
    add_1s_collisions(z, def_PDE_thermalization_Vars, frho_Xi[0], &frho_Xi[1]);
        
    if(verbose)
    {
        cout << " phot ";
        cout << fvec[0] << " " << define_PDE::Get_dXHI1s_dz_phot() << " " << fvec[0]+define_PDE::Get_dXHI1s_dz_phot() << " ";
        cout << fvec[1] << " " << define_PDE::Get_dXHeI1s_dz_phot() << " " << fvec[1]+define_PDE::Get_dXHeI1s_dz_phot()<< " ";
        cout << fvec[2] << " " << define_PDE::Get_dXHeII1s_dz_phot() << " " << fvec[2]+define_PDE::Get_dXHeII1s_dz_phot() << endl;
        
//        wait_f_r();
    }
    
    return;
}

//==================================================================================================
void do_derivative_Recfast_part(double z, int ind,
                                double XHI, double XHeI, double XHeII, double Te,
                                double Drho, double fXi[], bool verbose=0)
{
    static double yval[5], fvecp1[5], fvecm1[5];
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    
    yval[0]=XHI; yval[1]=XHeI; yval[2]=XHeII; yval[3]=Te; yval[4]=0.0;
    for(int k=0; k<5; k++) fvecp1[k]=fvecm1[k]=0.0;

    double y0=yval[ind];
    double Dy=y0*1.0e-6, drho_dz=0.0;

    //-----------------------------------------------------------------------
    // usual Recfast terms
    //-----------------------------------------------------------------------
    yval[ind]=y0+Dy;
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvecp1, 5);

    // add collisional ionization
    update_densities(z, DEF, yval[0], yval[1], yval[2]);
    if(ind==3) update_temperatures(z, DEF, Drho+Dy/DEF.Tg);
    add_1s_collisions(z, DEF, drho_dz, fvecp1);

    //-----------------------------------------------------------------------
    // usual Recfast terms
    //-----------------------------------------------------------------------
    yval[ind]=y0-Dy;
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvecm1, 5);

    // add collisional ionization
    update_densities(z, DEF, yval[0], yval[1], yval[2]);
    if(ind==3) update_temperatures(z, DEF, Drho-Dy/DEF.Tg);
    add_1s_collisions(z, DEF, drho_dz, fvecm1);

    //-----------------------------------------------------------------------
    // convert df/dTe into df/dDrho == df/dTe * Tg
    //-----------------------------------------------------------------------
    double dTe_dDrho=(ind==3 ? DEF.Tg : 1.0);
    // HI, HeI and HeII equations only
    for(int k=0; k<3; k++) fXi[k]+=(fvecp1[k]-fvecm1[k])/(2.0*Dy)*dTe_dDrho;
    
    //-----------------------------------------------------------------------
    // restore initial values
    //-----------------------------------------------------------------------
    yval[ind]=y0;
    update_densities(z, DEF, yval[0], yval[1], yval[2]);
    if(ind==3) update_temperatures(z, DEF, Drho);

    return;
}

/*
void do_numerical_derivative_PDE_part(int neq, double z, double Drho,
                                      int ind, double yv[], double f[])
{
    double y0=yv[ind];
    double Dy=y0*1.0e-6;

    if(Sol_ptr->fp1.size()==0){ Sol_ptr->fp1.resize(neq); Sol_ptr->fm1.resize(neq); }
    
    for(int k=0; k<neq; k++) Sol_ptr->fp1[k]=Sol_ptr->fm1[k]=0.0;
    
    yv[ind]=y0+Dy;
    PDE_CODE_def(neq, z, Sol_ptr->xarr, Sol_ptr->yarr, Drho, yv[0], yv[1], yv[2], *PDE_ptr, &Sol_ptr->fp1[0], -1);

    yv[ind]=y0-Dy;
    PDE_CODE_def(neq, z, Sol_ptr->xarr, Sol_ptr->yarr, Drho, yv[0], yv[1], yv[2], *PDE_ptr, &Sol_ptr->fm1[0], -1);

    for(int k=0; k<neq; k++) f[k]=(Sol_ptr->fp1[k]-Sol_ptr->fm1[k])/(2.0*Dy);
    
    yv[ind]=y0;
    PDE_CODE_def(neq, z, Sol_ptr->xarr, Sol_ptr->yarr, Drho, yv[0], yv[1], yv[2], *PDE_ptr, &Sol_ptr->fp1[0], -1);

    return;
}
*/

//==================================================================================================
//==================================================================================================
