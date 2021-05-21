//==================================================================================================
//
// update all redshift dependent variables
//
//==================================================================================================
void vars_PDE_def::update_densities(double z, double XHI, double XHeI, double XHeII)
{
    // update main fractions using solutions if available
    this->XHI   =(XHI  ==-1.0 ? cosm->X1s(z)    : XHI  );
    this->XHeI  =(XHeI ==-1.0 ? cosm->XHeI1s(z) : XHeI );
    this->XHeII =(XHeII==-1.0 ? cosm->XHeII1s(z): XHeII);

    Xp    =1.0-XHI;
    XHeIII=cosm->fHe()-XHeI-XHeII;
    Xe    =Xp+XHeII+2.0*XHeIII;

    // background values
    Hz    =cosm->H(z);
    dt_dz =-1.0/(Hz*(1.0+z));
    t_cos =cosm->t(z);
    NH    =cosm->NH(z);
    NHe   =cosm->NHe(z);

    // update derived densities
    Np    =NH*Xp;
    NHI   =NH*XHI;
    NHeI  =NH*XHeI;
    NHeII =NH*XHeII;
    NHeIII=NH*XHeIII;
    Ne    =NH*Xe;

    // optical depths
    dtau_C_dt=const_cl*const_sigT*Ne;
    dtau_C_dz=dtau_C_dt*dt_dz;
    alpha_h  =1.5*( Ne + NH + NHe);
    dyg_dlnz =const_kb_mec2*cosm->TCMB(z)*dtau_C_dt/Hz;

    // for decay with stimulated terms
    if(inputs.initial.pi_stim) t_dec = t_dec_stim(z, inputs.initial.x_dec, *cosm);
    else t_dec = t_cos;
    
    return;
}

//==================================================================================================
void vars_PDE_def::update_temperatures(double z, double Drho)
{
    rho=1.0+Drho;
    this->Drho=Drho;
    //
    Tz=cosm->TCMB(z);
    Tg=Tz*Tg_fac;
    Te=Tg*rho;
    phi =  1.0/rho;
    Dphi=-Drho/rho;
    //
    Th_z=const_kb_mec2*Tz;
    Th_g=const_kb_mec2*Tg;
    Th_e=const_kb_mec2*Te;
    //
    convert_drhog_dz=-compute_rho_g(Tg, 1.0)/ (alpha_h*Th_g);
    
    return;
}

//==================================================================================================
// compute approximate ye-parameter
//==================================================================================================
void vars_PDE_def::update_ye(double z, double Dz)
{
    //==============================================================================================
    // Compton y-parameter
    //==============================================================================================
    double new_yg_Int = Th_g*dtau_C_dt/(1.0+z)/Hz;
    double new_ye_Int = rho*new_yg_Int;
    double new_Dye_Int= Drho*new_yg_Int; // bug-fixed here... Oct 15th 2013
    
    double dum_I=new_ye_Int+ye_temp;
    dum_I*=-Dz*0.5;
    ye+=dum_I;
    
    dum_I=new_Dye_Int+Dye_temp;
    dum_I*=-Dz*0.5;
    Dye+=dum_I;
    
    dum_I=new_yg_Int+yg_temp;
    dum_I*=-Dz*0.5;
    yg+=dum_I;
    
    ye_temp =new_ye_Int;
    Dye_temp=new_Dye_Int;
    yg_temp =new_yg_Int;
    
    return;
}

//==================================================================================================
// update Gi integrals
//==================================================================================================
void vars_PDE_def::update_DGi_Integrals(const vector<double> &xarr,
                                        const vector<double> &yarr)
{
    compute_DGi_Integrals(xarr, yarr, Int_wx3, G31, DG31, G21, DG21);
    
    return;
}

//==================================================================================================
//==================================================================================================
