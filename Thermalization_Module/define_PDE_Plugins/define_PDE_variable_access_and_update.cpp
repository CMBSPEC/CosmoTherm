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
    DEF.dt_dz =-1.0/(DEF.Hz*(1.0+z));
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
    DEF.dtau_C_dz=DEF.dtau_C_dt*DEF.dt_dz;
    DEF.alpha_h  =1.5*( DEF.Ne + DEF.NH + DEF.NHe);
    DEF.dyg_dlnz =const_kb_mec2*DEF.cosm->TCMB(z)*DEF.dtau_C_dt/DEF.Hz;

    // for decay with stimulated terms
    if(DEF.inputs.initial.pi_stim) DEF.t_dec = t_dec_stim(z, DEF.inputs.initial.x_dec, *DEF.cosm);
    else DEF.t_dec = DEF.t_cos;
    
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
    DEF.convert_drhog_dz=-compute_rho_g(DEF.Tg, 1.0)/ (DEF.alpha_h*DEF.Th_g);
    
    return;
}

//==================================================================================================
// compute approximate ye-parameter
//==================================================================================================
void update_ye(double z, double Dz)
{
    vars_PDE_def &DEF=Get_def_PDE();
    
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
                          const vector<double> &yarr)
{
    vars_PDE_def &DEF=Get_def_PDE();
    
    compute_DGi_Integrals(xarr, yarr, DEF.Int_wx3, DEF.G31, DEF.DG31, DEF.G21, DEF.DG21);
    
    return;
}

//==================================================================================================
//
// access some variables
//
//==================================================================================================
namespace define_PDE
{
    double Get_Te() { return Get_def_PDE().Te; }
    
    double Get_Tz() { return Get_def_PDE().Tz; }
    
    double Get_Tg() { return Get_def_PDE().Tg; }
    
    double Get_Te_Tg() { return Get_Te()/Get_Tg(); } // == Te/Tg
    
    double Get_Tg_fac() { return Get_def_PDE().Tg_fac; }
    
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
    double Get_DG21_G21() { return Get_def_PDE().DG21/G21_Int_pl; }
    
    // fractional energy density in current distortion
    double Get_DG31_G31() { return Get_def_PDE().DG31/G31_Int_pl; }
    
    // fractional energy density in current distortion ONLY
    double Get_Drho_rho_d() { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/3.0; }
    
    // effective chemical potential mu=(3 DE_E-4DN_N)/kappa^c
    double Get_mueff() { return (3.0*Get_DG31_G31()-4.0*Get_DG21_G21())/kappa_Int_pl; }
    
    //==============================================================================================
    // y-parameters
    //==============================================================================================
    // == int The * Ne sigT c dt
    double Get_ye() { return Get_def_PDE().ye; }
    
    // == int (The-Thg) * Ne sigT c dt
    double Get_Dye() { return Get_def_PDE().Dye; }
    
    // == int Thg * Ne sigT c dt
    double Get_yg() { return Get_def_PDE().yg; }
    
    // == Thg * Ne sigT c / H
    double Get_dyg_dlnz() { return Get_def_PDE().dyg_dlnz; }
    
    // JC mod Oct 14th, 2013: this is more accurate
    double Get_Drhoe() { return Get_def_PDE().Drho; }
    
    //==============================================================================================
    // densities
    //==============================================================================================
    double Get_Xe() { return Get_def_PDE().Xe; }
    double Get_Xp() { return Get_def_PDE().Xp; }
    double Get_XHI() { return Get_def_PDE().XHI; }
    double Get_XHeI() { return Get_def_PDE().XHeI; }
    double Get_XHeII() { return Get_def_PDE().XHeII; }
    double Get_XHeIII() { return Get_def_PDE().XHeIII; }

    double Get_Ne() { return Get_def_PDE().Ne; }
    double Get_Np() { return Get_def_PDE().Np; }
    double Get_NHI(){ return Get_def_PDE().NHI; }
    double Get_NHeI(){ return Get_def_PDE().NHeI; }
    double Get_NHeII(){ return Get_def_PDE().NHeII; }
    double Get_NHeIII(){ return Get_def_PDE().NHeIII; }

    double Get_XHI1s() { return Get_def_PDE().XHI; }
    double Get_XHeI1s() { return Get_def_PDE().XHeI; }
    double Get_XHeII1s() { return Get_def_PDE().XHeII; }
    double Get_NHI1s(){ return Get_def_PDE().NHI; }
    double Get_NHeI1s(){ return Get_def_PDE().NHeI; }
    double Get_NHeII1s(){ return Get_def_PDE().NHeII; }

    //==============================================================================================
    // initial energy and number densities of photons etc
    //==============================================================================================
    double Get_Tg_i() { return Get_def_PDE().Tg_in; }
    double Get_Tg_rho_i() { return Get_def_PDE().Tg_rho_in; }
    double Get_Tg_N_i() { return Get_def_PDE().Tg_N_in; }
    double Get_DTg_Tz_i() { return Get_def_PDE().DTg_Tz_in; }
    double Get_DTg_rho_Tz_i() { return Get_def_PDE().DTg_rho_Tz_in; }
    double Get_DTg_N_Tz_i() { return Get_def_PDE().DTg_N_Tz_in; }
    double Get_DT_Tg_shift_tot() { return Get_def_PDE().DT_Tg_shift_tot; }

    // Ly-c net rate correction
    double Get_dXHI1s_dz_phot() { return Get_def_PDE().dXHI1s_dz_phot; }
    double Get_dXHeI1s_dz_phot() { return Get_def_PDE().dXHeI1s_dz_phot; }
    double Get_dXHeII1s_dz_phot() { return Get_def_PDE().dXHeII1s_dz_phot; }
}

//==================================================================================================
//==================================================================================================
