//==================================================================================================
//
// terms related to HI, HeI and HeII
//
//==================================================================================================
#include "evalode.Recfast.h"

void evaluate_all_Xi_parts(double z, double XHI, double XHeI, double XHeII, double Te,
                           double f[], bool verbose=0)
{
    static double yval[5], fvec[5];

    yval[0]=XHI;
    yval[1]=XHeI;
    yval[2]=XHeII;
    yval[3]=Te;
    yval[4]=0.0;
    
    for(int k=0; k<5; k++) fvec[k]=0.0;

    // usual Recfast terms
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvec, 5);
    
    f[0]+=fvec[0];
    f[1]+=fvec[1];
    f[2]+=fvec[2];

    // add Ly-c net rates
    f[0]+=define_PDE::Get_dXHI1s_dz_phot();
    f[1]+=define_PDE::Get_dXHeI1s_dz_phot();
    f[2]+=define_PDE::Get_dXHeII1s_dz_phot();
    
    // add collisional ionization
    f[0]+=define_PDE::Get_dXHI1s_dz_coll();
    f[1]+=define_PDE::Get_dXHeI1s_dz_coll();
    f[2]+=define_PDE::Get_dXHeII1s_dz_coll();
        
    if(verbose)
    {
        cout << fvec[0] << " phot " << define_PDE::Get_dXHI1s_dz_phot() << " " << fvec[0]+define_PDE::Get_dXHI1s_dz_phot() << " ";
        cout << fvec[1] << " " << define_PDE::Get_dXHeI1s_dz_phot() << " " << fvec[1]+define_PDE::Get_dXHeI1s_dz_phot()<< " ";
        cout << fvec[2] << " " << define_PDE::Get_dXHeII1s_dz_phot() << " " << fvec[2]+define_PDE::Get_dXHeII1s_dz_phot() << endl;

        cout << fvec[0] << " coll " << define_PDE::Get_dXHI1s_dz_coll() << " " << fvec[0]+define_PDE::Get_dXHI1s_dz_coll() << " ";
        cout << fvec[1] << " " << define_PDE::Get_dXHeI1s_dz_coll() << " " << fvec[1]+define_PDE::Get_dXHeI1s_dz_coll()<< " ";
        cout << fvec[2] << " " << define_PDE::Get_dXHeII1s_dz_coll() << " " << fvec[2]+define_PDE::Get_dXHeII1s_dz_coll() << endl;
    }
    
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


void do_numerical_derivative_Recfast_part(double z, int ind, double yval[], double fvec[])
{
    static double fvecp1[5], fvecm1[5], fvecp2[5], fvecm2[5];
    double y0=yval[ind];
    double Dy=y0*1.0e-6;
    
//    yval[ind]=y0+2.0*Dy;
//    evaluate_all_Xi_parts(z, yval, fvecp2);

    yval[ind]=y0+Dy;
    evaluate_all_Xi_parts(z, yval, fvecp1);

    yval[ind]=y0-Dy;
    evaluate_all_Xi_parts(z, yval, fvecm1);

//    yval[ind]=y0-2.0*Dy;
//    evaluate_all_Xi_parts(z, yval, fvecm2);

    yval[ind]=y0;

    // HI, HeI and HeII equations only
    //for(int k=0; k<5; k++) fvec[k]=(8.0*(fvecp1[k]-fvecm1[k])+fvecm2[k]-fvecp2[k])/(12.0*Dy);
    for(int k=0; k<5; k++) fvec[k]=(fvecp1[k]-fvecm1[k])/(2.0*Dy);

    return;
}
*/

//==================================================================================================
//==================================================================================================
