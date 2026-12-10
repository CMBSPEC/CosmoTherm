// Author: Jens Chluba

//==================================================================================================
//
// terms related to HI, HeI and HeII
//
//==================================================================================================
#include "evalode.Recfast.h"

//==================================================================================================
void evaluate_all_Xi_parts(double z, double XHI, double XHeI, double XHeII,
                           vars_PDE_def &DEF,
                           double frho_Xi[], bool verbose=0)
{
    static double yval[5], fvec[5];

    yval[0]=XHI; yval[1]=XHeI; yval[2]=XHeII; yval[3]=DEF.Te; yval[4]=0.0;
    for(int k=0; k<5; k++) fvec[k]=0.0;

    // usual Recfast terms. Here also reionization terms are added if switched on.
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvec, 5, DEF.inputs.derived.RF_Settings);
    
    frho_Xi[1]+=fvec[0];
    frho_Xi[2]+=fvec[1];
    frho_Xi[3]+=fvec[2];

    // add Ly-c net rates
    frho_Xi[1]+=DEF.Get_dXHI1s_dz_phot();
    frho_Xi[2]+=DEF.Get_dXHeI1s_dz_phot();
    frho_Xi[3]+=DEF.Get_dXHeII1s_dz_phot();
    
    // add collisional ionization
    add_1s_collisions(z, DEF, frho_Xi[0], &frho_Xi[1]);

    // ionizations, excitations and heating from photon source terms >10.2eV
    evaluate_ionization_heating_excitation_source(z, DEF, frho_Xi[0], &frho_Xi[1]);
    
    if(verbose)
    {
        cout << " phot ";
        
        cout << fvec[0] << " " << DEF.Get_dXHI1s_dz_phot()
                        << " " << fvec[0]+DEF.Get_dXHI1s_dz_phot() << " ";

        cout << fvec[1] << " " << DEF.Get_dXHeI1s_dz_phot()
                        << " " << fvec[1]+DEF.Get_dXHeI1s_dz_phot()<< " ";

        cout << fvec[2] << " " << DEF.Get_dXHeII1s_dz_phot()
                        << " " << fvec[2]+DEF.Get_dXHeII1s_dz_phot() << endl;
        
//        wait_f_r();
    }
    
    return;
}

////==================================================================================================
//void do_derivative_Recfast_part(double z, vars_PDE_def &DEF, int ind,
//                                double XHI, double XHeI, double XHeII, double Te,
//                                double Drho, double f_Te_Xi[], bool verbose=0)
//{
//    static double yval[5], fvecp1[5], fvecm1[5];
//    RecPars RFS=Get_derived_def_PDE().RF_Settings;
//
//    yval[0]=XHI; yval[1]=XHeI; yval[2]=XHeII; yval[3]=Te; yval[4]=0.0;
//    for(int k=0; k<5; k++) fvecp1[k]=fvecm1[k]=0.0;
//
//    double y0=yval[ind];
//    double Dy=y0*1.0e-7+1.0e-40, drhop_dz=0.0, drhom_dz=0.0;
//
//    //-----------------------------------------------------------------------
//    // usual Recfast terms
//    //-----------------------------------------------------------------------
//    yval[ind]=y0+Dy;
//    evaluate_Recfast_System_HIHeIHeII(z, yval, fvecp1, 5, RFS);
//
//    // add collisional ionization
//    DEF.update_densities(z, yval[0], yval[1], yval[2]);
//    if(ind==3) DEF.update_temperatures(z, Drho+Dy/DEF.Tg);
//    add_1s_collisions(z, DEF, drhop_dz, fvecp1);
//
//    //-----------------------------------------------------------------------
//    // usual Recfast terms
//    //-----------------------------------------------------------------------
//    yval[ind]=y0-Dy;
//    evaluate_Recfast_System_HIHeIHeII(z, yval, fvecm1, 5, RFS);
//
//    // add collisional ionization
//    DEF.update_densities(z, yval[0], yval[1], yval[2]);
//    if(ind==3) DEF.update_temperatures(z, Drho-Dy/DEF.Tg);
//    add_1s_collisions(z, DEF, drhom_dz, fvecm1);
//
//    //-----------------------------------------------------------------------
//    // convert df/dTe into df/dDrho == df/dTe * Tg
//    //-----------------------------------------------------------------------
//    double dTe_dDrho=(ind==3 ? DEF.Tg : 1.0);
//    // terms for Te equation
//    f_Te_Xi[0]+=(drhop_dz-drhom_dz)/(2.0*Dy)*dTe_dDrho;
//    // HI, HeI and HeII equations only
//    for(int k=0; k<3; k++) f_Te_Xi[k+1]+=(fvecp1[k]-fvecm1[k])/(2.0*Dy)*dTe_dDrho;
//
//    //-----------------------------------------------------------------------
//    // restore initial values
//    //-----------------------------------------------------------------------
//    yval[ind]=y0;
//    DEF.update_densities(z, yval[0], yval[1], yval[2]);
//    if(ind==3) DEF.update_temperatures(z, Drho);
//
//    return;
//}

//==================================================================================================
void do_derivative_Recfast_part(double z, vars_PDE_def &DEF, int ind,
                                double XHI, double XHeI, double XHeII, double Drho,
                                double f_Te_Xi[], bool verbose=0)
{
    //-----------------------------------------------------------------------
    // rho derivative
    //-----------------------------------------------------------------------
    if(ind==3)
    {
        add_1s_collisions_drho(z, DEF, DEF.Te, f_Te_Xi[0], &f_Te_Xi[1]);
        return;
    }

    //-----------------------------------------------------------------------
    // setup for other cases
    //-----------------------------------------------------------------------
    static double yval[5], fvecp1[5], fvecm1[5];
    RecPars RFS=DEF.inputs.derived.RF_Settings;

    yval[0]=XHI; yval[1]=XHeI; yval[2]=XHeII; yval[3]=DEF.Te; yval[4]=0.0;
    for(int k=0; k<5; k++) fvecp1[k]=fvecm1[k]=0.0;

    double y0=yval[ind];
    double Dy=y0*1.0e-7+1.0e-40, drhop_dz=0.0, drhom_dz=0.0;

    //-----------------------------------------------------------------------
    // usual Recfast terms
    //-----------------------------------------------------------------------
    yval[ind]=y0+Dy;
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvecp1, 5, RFS);

    // add collisional ionization
    DEF.update_densities(z, yval[0], yval[1], yval[2]);
    add_1s_collisions(z, DEF, drhop_dz, fvecp1);
    
    // ionizations, excitations and heating from photon source terms >10.2eV
    evaluate_ionization_heating_excitation_source(z, DEF, drhop_dz, fvecp1);

    //-----------------------------------------------------------------------
    // usual Recfast terms
    //-----------------------------------------------------------------------
    yval[ind]=y0-Dy;
    evaluate_Recfast_System_HIHeIHeII(z, yval, fvecm1, 5, RFS);

    // add collisional ionization
    DEF.update_densities(z, yval[0], yval[1], yval[2]);
    add_1s_collisions(z, DEF, drhom_dz, fvecm1);

    // ionizations, excitations and heating from photon source terms >10.2eV
    evaluate_ionization_heating_excitation_source(z, DEF, drhom_dz, fvecm1);

    //-----------------------------------------------------------------------
    // convert df/dTe into df/dDrho == df/dTe * Tg
    //-----------------------------------------------------------------------
    double dTe_dDrho=(ind==3 ? DEF.Tg : 1.0);
    // terms for Te equation
    f_Te_Xi[0]+=(drhop_dz-drhom_dz)/(2.0*Dy)*dTe_dDrho;
    // HI, HeI and HeII equations only
    for(int k=0; k<3; k++) f_Te_Xi[k+1]+=(fvecp1[k]-fvecm1[k])/(2.0*Dy)*dTe_dDrho;

    //-----------------------------------------------------------------------
    // restore initial values
    //-----------------------------------------------------------------------
    yval[ind]=y0;
    DEF.update_densities(z, yval[0], yval[1], yval[2]);

    return;
}

//==================================================================================================
//==================================================================================================
