//==================================================================================================
//
// Collisional ionization and heating terms
//
//==================================================================================================
#include "Collisional_cross_sections.h"

using namespace add_Lyc_absorption_functions;

//==================================================================================================
void compute_collision_rates(double Ne, double Te, double &CicHI, double &CicHeI, double &CicHeII)
{
    //==============================================================================================
    // Mihalas
    //==============================================================================================
    //CicHI  =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HI()  , Te, sigma_Lyc_HI_nuc()  );
    //CicHeI =Cic_exp_Mihalas_HI_HeI(Ne, nu_ion_Lyc_HeI() , Te, sigma_Lyc_HeI_nuc() );
    //CicHeII=Cic_exp_Mihalas_HeII  (Ne, nu_ion_Lyc_HeII(), Te, sigma_Lyc_HeII_nuc());
    //==============================================================================================
    // Draine approximations
    //==============================================================================================
    //CicHI  =Ne*Ric_expxc_HI(Te);
    //CicHeI =Ne*Ric_expxc_HeI(Te);
    //==============================================================================================
    // Bell for HI, HeI and HeII
    //==============================================================================================
    CicHI  =Ne*Ric_expxc_HI_Bell  (const_h_kb*nu_ion_Lyc_HI()  /Te);
    CicHeI =Ne*Ric_expxc_HeI_Bell (const_h_kb*nu_ion_Lyc_HeI() /Te);
    CicHeII=Ne*Ric_expxc_HeII_Bell(const_h_kb*nu_ion_Lyc_HeII()/Te);

    return;
}

//==================================================================================================
void add_1s_collisions_RFpp(double z, const vars_PDE_def &V, double &drho_dz, double dfXi_coll[])
{
    double fvec[]={0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    evaluate_collisions_BD_RF(z, V.Hz, V.cosm->fHe(), V.NH*1.0e+6, V.Xe,
                              V.XHI, V.Xp, V.XHeI, V.XHeII, V.Te, fvec);

    dfXi_coll[0]+=fvec[0];
    dfXi_coll[1]+=fvec[1];
    dfXi_coll[2]+=fvec[2];
    drho_dz     +=fvec[4]/V.Tg;

    return;
}

//==================================================================================================
void add_1s_collisions(double z, const vars_PDE_def &V, double &drho_dz, double dfXi_coll[])
{
    if(V.inputs.initial.include_collisions==0) return;

//    // explicitly use Recfast++ setup for collisions
//    if(z<=1.0e+3){ add_1s_collisions_RFpp(z, V, drho_dz, dfXi_coll); return; }

    double NHI1s =define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();

    double NHI1s_eq =V.Ne*V.Np*gHI1s_eq(V.Te);
    double NHeI1s_eq=V.Ne*V.NHeII*gHeI1s_eq(V.Te), NHeII1s_eq=V.Ne*V.NHeIII*gHeII1s_eq(V.Te);

    //==============================================================================================
    // collisional ionization
    //==============================================================================================
    double CicHI, CicHeI, CicHeII;
    compute_collision_rates(V.Ne, V.Te, CicHI, CicHeI, CicHeII);

    //==============================================================================================
    // evaluate net rates
    //==============================================================================================
    double xec, DR;
    
    xec=const_h_kb*nu_ion_Lyc_HI()/V.Te;
    DR= CicHI  * (NHI1s_eq  -NHI1s  *exp(-xec)) * V.dt_dz; // XHI --> XeHII
    dfXi_coll[0]+=DR/V.NH;
    drho_dz+=xec * V.Te/V.Tg * DR / V.alpha_h;

    xec=const_h_kb*nu_ion_Lyc_HeI()/V.Te;
    DR= CicHeI * (NHeI1s_eq -NHeI1s *exp(-xec)) * V.dt_dz; // XHeI --> XeHeII
    dfXi_coll[1]+=DR/V.NH;
    dfXi_coll[2]-=DR/V.NH;
    drho_dz+=xec * V.Te/V.Tg * DR / V.alpha_h;

    xec=const_h_kb*nu_ion_Lyc_HeII()/V.Te;
    DR= CicHeII* (NHeII1s_eq-NHeII1s*exp(-xec)) * V.dt_dz; // XHeII --> XeHeIII
    dfXi_coll[2]+=DR/V.NH;
    drho_dz+=xec * V.Te/V.Tg * DR / V.alpha_h;

    return;
}

//==================================================================================================
void add_1s_collisions_drho(double z, double Te, double &drho_dz, double dfXi_coll[])
{
    const vars_PDE_def &V=Get_def_PDE();

    if(V.inputs.initial.include_collisions==0) return;

    double NHI1s =define_PDE::Get_NHI1s();
    double NHeI1s=define_PDE::Get_NHeI1s(), NHeII1s=define_PDE::Get_NHeII1s();

    double NHI1s_eq =V.Ne*V.Np*gHI1s_eq(Te);
    double NHeI1s_eq=V.Ne*V.NHeII*gHeI1s_eq(Te), NHeII1s_eq=V.Ne*V.NHeIII*gHeII1s_eq(Te);

    //==============================================================================================
    // collisional ionization
    //==============================================================================================
    double CicHI, CicHeI, CicHeII;
    compute_collision_rates(V.Ne, Te, CicHI, CicHeI, CicHeII);

    //==============================================================================================
    // derivatives with respect to Te
    //==============================================================================================
    double DTe=Te*1.0e-7+1.0e-40;
    double CicHIp, CicHeIp, CicHeIIp;
    double CicHIm, CicHeIm, CicHeIIm;
    compute_collision_rates(V.Ne, Te+DTe, CicHIp, CicHeIp, CicHeIIp);
    compute_collision_rates(V.Ne, Te-DTe, CicHIm, CicHeIm, CicHeIIm);

    double dCicHI_dTe  =(CicHIp  -CicHIm  )/(2.0*DTe);
    double dCicHeI_dTe =(CicHeIp -CicHeIm )/(2.0*DTe);
    double dCicHeII_dTe=(CicHeIIp-CicHeIIm)/(2.0*DTe);

    //==============================================================================================
    // evaluate net rates
    //==============================================================================================
    double xec, DR;

    xec=const_h_kb*nu_ion_Lyc_HI()/Te;
    DR = dCicHI_dTe  * (NHI1s_eq  -NHI1s *exp(-xec));           // XHI --> XeHII
    // g_i ~ 1/T^1.5 --> dg_i/dTe = - 1.5 * g_i / Te;
    DR+=-CicHI * (1.5*NHI1s_eq + NHI1s *xec*exp(-xec))/Te;
    DR*= V.dt_dz * V.Tg;                                        // df/drho = df/dT * Tg
    dfXi_coll[0]+=DR/V.NH;
    drho_dz+=xec * Te/V.Tg * DR / V.alpha_h;

    xec=const_h_kb*nu_ion_Lyc_HeI()/Te;
    DR = dCicHeI_dTe  * (NHeI1s_eq  -NHeI1s *exp(-xec));        // XHeI --> XeHeII
    // g_i ~ 1/T^1.5 --> dg_i/dTe = - 1.5 * g_i / Te;
    DR+=-CicHeI * (1.5*NHeI1s_eq + NHeI1s *xec*exp(-xec))/Te;
    DR*= V.dt_dz * V.Tg;                                        // df/drho = df/dT * Tg
    dfXi_coll[1]+=DR/V.NH;
    dfXi_coll[2]-=DR/V.NH;
    drho_dz+=xec * Te/V.Tg * DR / V.alpha_h;

    xec=const_h_kb*nu_ion_Lyc_HeII()/Te;
    DR = dCicHeII_dTe  * (NHeII1s_eq  -NHeII1s *exp(-xec));     // XHeII --> XeHeIII
    // g_i ~ 1/T^1.5 --> dg_i/dTe = - 1.5 * g_i / Te;
    DR+=-CicHeII * (1.5*NHeII1s_eq + NHeII1s *xec*exp(-xec))/Te;
    DR*= V.dt_dz * V.Tg;                                        // df/drho = df/dT * Tg
    dfXi_coll[2]+=DR/V.NH;
    drho_dz+=xec * Te/V.Tg * DR / V.alpha_h;

    return;
}

//==================================================================================================
//==================================================================================================
