//==================================================================================================
//
// Collisional ionization and heating terms
//
//==================================================================================================
#include "Collisional_cross_sections.h"

using namespace add_Lyc_absorption_functions;

//==================================================================================================
void add_1s_collisions(double z, vars_PDE_def &V, double &drho_dz, double dfXi_coll[])
{
    if(V.inputs.initial.include_collisions==0) return;
    
    double Ne=V.Ne, Np=V.Np; double Te=V.Te;
    double NHI1s =define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();

    double NHI1s_eq =Ne*Np*gHI1s_eq(Te);
    double NHeI1s_eq=Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_eq=Ne*V.NHeIII*gHeII1s_eq(Te);

    // collisional ionization
    double CicHI  =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HI()  , Te, sigma_Lyc_HI_nuc()  );
    double CicHeI =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HeI() , Te, sigma_Lyc_HeI_nuc() );
    double CicHeII=Cic_exp_Mihalas_HeII  (Ne, nu_ion_Lyc_HeII(), Te, sigma_Lyc_HeII_nuc());

    double xec, DR;
    double nu_rho=const_h_kb / V.alpha_h / V.Tg; //  conversion nu * DR -> Drho
    
    xec=const_h_kb*nu_ion_Lyc_HI()/Te;
    DR= CicHI  * (NHI1s_eq  -NHI1s  *exp(-xec)) * V.dt_dz;
    dfXi_coll[0]+=DR/V.NH;
    if(V.inputs.initial.include_collisions>1) drho_dz+=-nu_ion_Lyc_HI()*DR*nu_rho;
        
    xec=const_h_kb*nu_ion_Lyc_HeI()/Te;
    DR= CicHeI * (NHeI1s_eq -NHeI1s *exp(-xec)) * V.dt_dz; // XHeI --> XeHeII
    dfXi_coll[1]+=DR/V.NH;
    dfXi_coll[2]-=DR/V.NH;
    if(V.inputs.initial.include_collisions>1) drho_dz+=-nu_ion_Lyc_HeI()*DR*nu_rho;

    xec=const_h_kb*nu_ion_Lyc_HeII()/Te;
    DR= CicHeII* (NHeII1s_eq-NHeII1s*exp(-xec)) * V.dt_dz; // XHeII --> XeHeIII
    dfXi_coll[2]+=DR/V.NH;
    dfXi_coll[3]-=DR/V.NH;
    if(V.inputs.initial.include_collisions>1) drho_dz+=-nu_ion_Lyc_HeII()*DR*nu_rho;

    return;
}

//==================================================================================================
//==================================================================================================
