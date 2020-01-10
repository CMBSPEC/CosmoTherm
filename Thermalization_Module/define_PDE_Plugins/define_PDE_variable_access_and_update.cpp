//==================================================================================================
//
// update all redshift dependent variables
//
//==================================================================================================
void update_densities(double z, vars_PDE_def &DEF, double XHI=-1.0, double XHeI=-1.0, double XHeII=-1.0)
{
    // update main fractions using solutions if available
    DEF.XHI   =(XHI  ==-1.0 ? DEF.cosm->X1s(z)    : XHI  );
    DEF.XHeI  =(XHeI ==-1.0 ? DEF.cosm->XHeI1s(z) : XHeI );
    DEF.XHeII =(XHeII==-1.0 ? DEF.cosm->XHeII1s(z): XHeII);

    DEF.Xp    =1.0-DEF.XHI;
    DEF.XHeIII=DEF.cosm->fHe()-DEF.XHeI-DEF.XHeII;
    DEF.Xe    =DEF.Xp+DEF.XHeII+2.0*DEF.XHeIII;

    // background values
    DEF.Hz    =DEF.cosm->H(z);
    DEF.t_cos =DEF.cosm->t(z);
    DEF.NH    =DEF.cosm->NH(z);
    DEF.NHe   =DEF.cosm->NHe(z);

    // update derived densities
    DEF.Np    =DEF.NH*DEF.Xp;
    DEF.NHI   =DEF.NH*DEF.XHI;
    DEF.NHeI  =DEF.NH*DEF.XHeI;
    DEF.NHeII =DEF.NH*DEF.XHeII;
    DEF.NHeIII=DEF.NH*DEF.XHeIII;
    DEF.Ne    =DEF.NH*DEF.Xe;

    // optical depths
    DEF.dtau_C_dt=const_cl*const_sigT*DEF.Ne;
    DEF.dtau_C_dz=-DEF.dtau_C_dt/(DEF.Hz*(1.0+z));
    DEF.alpha_h  =1.5*( DEF.Ne + DEF.NH + DEF.NHe);
    DEF.dyg_dlnz =const_kb_mec2*DEF.cosm->TCMB(z)*DEF.dtau_C_dt/DEF.Hz;
   
    return;
}

//==================================================================================================
void update_temperatures(double z, vars_PDE_def &DEF, double Drho)
{
    DEF.rho=1.0+Drho;
    DEF.Drho=Drho;
    //
    DEF.Tz=DEF.cosm->TCMB(z);
    DEF.Tg=DEF.Tz*DEF.Tg_fac;
    DEF.Te=DEF.Tg*DEF.rho;
    DEF.phi =  1.0/DEF.rho;
    DEF.Dphi=-Drho/DEF.rho;
    //
    DEF.Th_z=const_kb_mec2*DEF.Tz;
    DEF.Th_g=const_kb_mec2*DEF.Tg;
    DEF.Th_e=const_kb_mec2*DEF.Te;
    //
    DEF.kappa_g_h=compute_rho_g(DEF.Tg, 1.0)*DEF.dtau_C_dz/DEF.alpha_h;
    
    return;
}

//==================================================================================================
// compute approximate ye-parameter
//==================================================================================================
void update_ye(double z, double Dz)
{
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    
    //==============================================================================================
    // Compton y-parameter
    //==============================================================================================
    double new_yg_Int = DEF.Th_g*DEF.dtau_C_dt/(1.0+z)/DEF.Hz;
    double new_ye_Int = DEF.rho*new_yg_Int;
    double new_Dye_Int= DEF.Drho*new_yg_Int; // bug-fixed here... Oct 15th 2013
    
    double dum_I=new_ye_Int+DEF.ye_temp;
    dum_I*=-Dz*0.5;
    DEF.ye+=dum_I;
    
    dum_I=new_Dye_Int+DEF.Dye_temp;
    dum_I*=-Dz*0.5;
    DEF.Dye+=dum_I;
    
    dum_I=new_yg_Int+DEF.yg_temp;
    dum_I*=-Dz*0.5;
    DEF.yg+=dum_I;
    
    DEF.ye_temp =new_ye_Int;
    DEF.Dye_temp=new_Dye_Int;
    DEF.yg_temp =new_yg_Int;
    
    return;
}

//==================================================================================================
// update Gi integrals
//==================================================================================================
void update_DGi_Integrals(const vector<double> &xarr,
                          const vector<double> &yarr,
                          const vector<double> Int_li)
{
    vars_PDE_def &DEF=def_PDE_thermalization_Vars;
    
    compute_DGi_Integrals(xarr, yarr, Int_li, DEF.G31, DEF.DG31, DEF.G21, DEF.DG21);
    
    return;
}

//==================================================================================================
//
// access some variables
//
//==================================================================================================
namespace define_PDE
{
    double Get_Te() { return def_PDE_thermalization_Vars.Te; }
    
    double Get_Tz() { return def_PDE_thermalization_Vars.Tz; }
    
    double Get_Tg() { return def_PDE_thermalization_Vars.Tg; }
    
    double Get_Te_Tg() { return Get_Te()/Get_Tg(); } // == Te/Tg
    
    double Get_Tg_fac() { return def_PDE_thermalization_Vars.Tg_fac; }
    
    //==============================================================================================
    // effective temperature with respect to rho
    //==============================================================================================
    double Get_Tg_eff_rho() {return Get_Tg()*pow(1.0+Get_DG31_G31(), 0.25);}
    
    //==============================================================================================
    // effective temperature with respect to N
    //==============================================================================================
    double Get_Tg_eff_N() {return Get_Tg()*pow(1.0+Get_DG21_G21(), 1.0/3.0);}
    
    double Get_DTg_eff_N() // JC mod May, 2015
    {
        double del=Get_DG21_G21();
        
        if(fabs(del) < 1.0e-4)
            return Get_Tg()*del/3.0*( 1.0-del*(1.0/3.0-del*(5.0/27.0-10.0/81.0*del)) );
        
        return Get_Tg()*( pow(1.0+del, 1.0/3.0)-1.0 );
    }
    
    //==============================================================================================
    // integrals over numerical solution
    //==============================================================================================
    // fractional number density in current distortion
    double Get_DG21_G21() { return def_PDE_thermalization_Vars.DG21/G21_Int_pl; }
    
    // fractional energy density in current distortion
    double Get_DG31_G31() { return def_PDE_thermalization_Vars.DG31/G31_Int_pl; }
    
    // fractional energy density in current distortion ONLY
    double Get_Drho_rho_d() { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/3.0; }
    
    // effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
    double Get_mueff() { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/kappa_Int_pl; }
    
    //==============================================================================================
    // y-parameters
    //==============================================================================================
    // == int The * Ne sigT c dt
    double Get_ye() { return def_PDE_thermalization_Vars.ye; }
    
    // == int (The-Thg) * Ne sigT c dt
    double Get_Dye() { return def_PDE_thermalization_Vars.Dye; }
    
    // == int Thg * Ne sigT c dt
    double Get_yg() { return def_PDE_thermalization_Vars.yg; }
    
    // == Thg * Ne sigT c / H
    double Get_dyg_dlnz() { return def_PDE_thermalization_Vars.dyg_dlnz; }
    
    // JC mod Oct 14th, 2013: this is more accurate
    double Get_Drhoe() { return def_PDE_thermalization_Vars.Drho; }
    
    //==============================================================================================
    // densities
    //==============================================================================================
    double Get_Xe() { return def_PDE_thermalization_Vars.Xe; }
    double Get_Xp() { return def_PDE_thermalization_Vars.Xp; }
    double Get_XHI() { return def_PDE_thermalization_Vars.XHI; }
    double Get_XHeI() { return def_PDE_thermalization_Vars.XHeI; }
    double Get_XHeII() { return def_PDE_thermalization_Vars.XHeII; }
    double Get_XHeIII() { return def_PDE_thermalization_Vars.XHeIII; }

    double Get_Ne() { return def_PDE_thermalization_Vars.Ne; }
    double Get_Np() { return def_PDE_thermalization_Vars.Np; }
    double Get_NHI(){ return def_PDE_thermalization_Vars.NHI; }
    double Get_NHeI(){ return def_PDE_thermalization_Vars.NHeI; }
    double Get_NHeII(){ return def_PDE_thermalization_Vars.NHeII; }
    double Get_NHeIII(){ return def_PDE_thermalization_Vars.NHeIII; }

    double Get_XHI1s() { return def_PDE_thermalization_Vars.XHI; }
    double Get_XHeI1s() { return def_PDE_thermalization_Vars.XHeI; }
    double Get_XHeII1s() { return def_PDE_thermalization_Vars.XHeII; }
    double Get_NHI1s(){ return def_PDE_thermalization_Vars.NHI; }
    double Get_NHeI1s(){ return def_PDE_thermalization_Vars.NHeI; }
    double Get_NHeII1s(){ return def_PDE_thermalization_Vars.NHeII; }

    //==============================================================================================
    // initial energy and number densities of photons etc
    //==============================================================================================
    double Get_Tg_i() { return def_PDE_thermalization_Vars.Tg_in; }
    double Get_Tg_rho_i() { return def_PDE_thermalization_Vars.Tg_rho_in; }
    double Get_Tg_N_i() { return def_PDE_thermalization_Vars.Tg_N_in; }
    double Get_DTg_Tz_i() { return def_PDE_thermalization_Vars.DTg_Tz_in; }
    double Get_DTg_rho_Tz_i() { return def_PDE_thermalization_Vars.DTg_rho_Tz_in; }
    double Get_DTg_N_Tz_i() { return def_PDE_thermalization_Vars.DTg_N_Tz_in; }
    double Get_DT_Tg_shift_tot() { return def_PDE_thermalization_Vars.DT_Tg_shift_tot; }

    // Ly-c net rate correction
    double Get_dXHI1s_dz_phot() { return def_PDE_thermalization_Vars.dXHI1s_dz_phot; }
    double Get_dXHeI1s_dz_phot() { return def_PDE_thermalization_Vars.dXHeI1s_dz_phot; }
    double Get_dXHeII1s_dz_phot() { return def_PDE_thermalization_Vars.dXHeII1s_dz_phot; }

    // collisional ionization
    double Get_dXHI1s_dz_coll() { return def_PDE_thermalization_Vars.DXHI_coll; }
    double Get_dXHeI1s_dz_coll() { return def_PDE_thermalization_Vars.DXHeI_coll; }
    double Get_dXHeII1s_dz_coll() { return def_PDE_thermalization_Vars.DXHeII_coll; }

    // Ly-c net rate correction for each frequency
    double Get_ddXHI1s_dzdyi_phot(int i)
    { return def_PDE_thermalization_Vars.DXHI1s_Lyc_x[i]; }
    double Get_ddXHeI1s_dzdyi_phot(int i)
    { return def_PDE_thermalization_Vars.DXHeI1s_Lyc_x[i]; }
    double Get_ddXHeII1s_dzdyi_phot(int i)
    { return def_PDE_thermalization_Vars.DXHeII1s_Lyc_x[i]; }
}

//==================================================================================================
//==================================================================================================
