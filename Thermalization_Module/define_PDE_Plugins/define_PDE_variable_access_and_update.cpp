// Author: Jens Chluba

//==================================================================================================
//
// update all redshift dependent variables
//
//==================================================================================================
void vars_PDE_def::update_densities(double z, double XHIv, double XHeIv, double XHeIIv)
{
    this->z=z;

    // update main fractions using solutions if available
    XHI   =XHIv;
    XHeI  =XHeIv;
    XHeII =XHeIIv;

    Xp    =1.0-XHI;
    XHeIII=cosm->fHe()-XHeI-XHeII;
    Xe    =Xp+XHeII+2.0*XHeIII;

    // background values
    Hz    =calc_Hz(z);
    dt_dz =-1.0/(Hz*(1.0+z));
    t_cos =calc_tz(z);
    NH    =cosm->NH(z);
    NHe   =cosm->NHe(z);

    // update derived densities
    Np    =NH*Xp;
    NHI   =NH*XHI;
    NHeI  =NH*XHeI;
    NHeII =NH*XHeII;
    NHeIII=NH*XHeIII;
    Ne    =NH*Xe;
    Nb    =Ne+NH+NHe;

    // optical depths
    dtau_C_dt=const_cl*const_sigT*Ne;
    dtau_C_dz=dtau_C_dt*dt_dz;
    alpha_h  =1.5*( Ne + NH + NHe);
    dyg_dlnz =const_kb_mec2*cosm->TCMB(z)*dtau_C_dt/Hz;

    // for decay with stimulated terms
    if(inputs.initial.PIpars.stim) t_dec = inputs.initial.PIpars.t_dec_stim(z, *cosm);
    else t_dec = t_cos;
    
    //this->show();
    
    return;
}

// use internal XHI, XHeI & XHeII or cosmos if nODE==1
void vars_PDE_def::update_densities(double z)
{
    if(nODE==1) update_densities_cosm(z);
    else update_densities(z, XHI, XHeI, XHeII);
    return;
}

// use cosmology object to update
void vars_PDE_def::update_densities_cosm(double z)
{ update_densities(z, cosm->X1s(z), cosm->XHeI1s(z), cosm->XHeII1s(z)); return; }

//==================================================================================================
// comment: if densities are also updated call those setups first!
//==================================================================================================
void vars_PDE_def::update_temperatures(double z, double Drhov)
{
    this->z=z;
    Drho=Drhov;
    rho=1.0+Drho;

    Tz=cosm->TCMB(z);
    Tg=Tz*Tg_Tz;
    Te=Tg*rho;
    phi =  1.0/rho;
    Dphi=-Drho/rho;

    Th_z=const_kb_mec2*Tz;
    Th_g=const_kb_mec2*Tg;
    Th_e=const_kb_mec2*Te;

    // to include rel. correction to C_V
    lambda_h=dlambda_h_dThe=0.0;
    if(runflags.include_rel_corrs)
    {
        if(Th_e>0.2) throw_error("update_temperatures", "lambda_h inaccurate", 1);
        lambda_h=2.5*Th_e*Ne/Nb*(1.0-3.0/2.0*Th_e+9.0/8.0*Th_e*Th_e);
        dlambda_h_dThe=2.5*Ne/Nb*(1.0-3.0*Th_e+27.0/8.0*Th_e*Th_e);
    }

    CV=alpha_h*(1.0+lambda_h);
    convert_drhog_dz=-compute_rho_g(Tg, 1.0)/ (CV*Th_g);
    
    return;
}

// use stored Drho
void vars_PDE_def::update_temperatures(double z)
{ update_temperatures(z, Drho); return; }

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
// DCpack emissivity on the grid
//==================================================================================================
#ifdef COSMOTHERM_HAS_DCPACK
// Evaluate H_DC_Tz across the active grid. DCpack projects the Wien fit once
// at this temperature and reuses it at every frequency.
static void DCpack_H_grid(const vars_PDE_def &V, double r, vector<double> &H)
{
    const int nl=V.runflags.buf, nu=V.nx-nl;
    const double r2=r*r, r5=r2*r2*r;
    if(!(r5>0.0 && isfinite(r5))) throw domain_error("Invalid DC temperature ratio T_N/Tg");

    H.assign(V.nx, 0.0);
    for(int i=nl; i<nu; i++) H[i]=V.x[i]/r;

    vector<DC_mixing_matrix::Coefficients> rates;
    DC_mixing_matrix::setup_coefficients(H, V.Th_g*r, rates);
    for(int i=nl; i<nu; i++) H[i]=r5*rates[i].H_DC;
}

// On a fixed grid the DCpack fit depends only on the reference temperature
// and T_N/Tg. Reuse it across the residual, Jacobian and changes in Te.
static void update_DCpack_emissivity(vars_PDE_def &V, double TN_Tg)
{
    if(V.DCpack_Th_g==V.Th_g && V.DCpack_TN_Tg==TN_Tg) return;

    const double kappa=const_kappa_dc*V.Th_g*V.Th_g*I4_Int_pl;
    DCpack_H_grid(V, TN_Tg, V.Gdc);
    for(int i=V.runflags.buf; i<V.nx-V.runflags.buf; i++) V.Gdc[i]*=kappa;
    V.DCpack_Th_g=V.Th_g;
    V.DCpack_TN_Tg=TN_Tg;
}
#endif

//==================================================================================================
// update Gaunt factors
//==================================================================================================
void vars_PDE_def::update_Gaunt_factors()
{
    int emission_mode=inputs.initial.emission_mode;
    int nl=runflags.buf, nu=nx-runflags.buf;

    fill(Gbr.begin(), Gbr.end(), 0.0);
    if(emission_mode!=5 || z<=2.0e+3)
    {
        fill(Gdc.begin(), Gdc.end(), 0.0);
        DCpack_Th_g=-1.0;
    }

    if(emission_mode==0 || emission_mode==2 || emission_mode==5)
        for(int i=nl; i<nu; i++) Gbr[i]=Gaunt_fac_BR(x[i], Tg, Te, Np, NHeII, NHeIII);
    else if(emission_mode==3 || emission_mode==4)
        for(int i=nl; i<nu; i++) Gbr[i]=Gaunt_fac_BR_brpack(x[i], Tg, Te, Np, NHeII, NHeIII);

    if(z>2.0e+3 && (emission_mode==0 || emission_mode==1 || emission_mode==4))
    {
        double fc=(nOAE==1 ? Idc/I4_Int_pl : 1.0);

        for(int i=nl; i<nu; i++) Gdc[i]=fc*Gaunt_fac_DC(x[i], Tg, Te, Np, NHeII, NHeIII);
    }
#ifdef COSMOTHERM_HAS_DCPACK
    else if(z>2.0e+3 && emission_mode==5) update_DCpack_emissivity(*this, 1.0+Theta_N);
#endif

    // In mode 5 Gdc is a physical emissivity. Convert it to a Gaunt factor
    // at the trial electron temperature only when computing DC-equivalent.
    if(emission_mode==5) Gtot=Gbr;
    else for(int i=0; i<nx; i++) Gtot[i]=Gdc[i]+Gbr[i];

    return;
}

//==================================================================================================
// update Gi integrals
//==================================================================================================
void vars_PDE_def::update_DGi_Integrals()
{
    compute_DGi_Integrals(x, Dnx, Int_wx3, G31, DG31, G21, DG21, runflags.buf);

    if(inputs.initial.emission_mode==5)
    {
        // Report the same blackbody moment that H_DC_Tz includes. In grid units
        // x^4 dx gives (TN/Tg)^5. Keep the small difference from unity accurate.
        DIdc=I4_Int_pl*special_func_photon_integrals(Get_DTg_Tg_eff_N(), 5.0);
        Idc=I4_Int_pl+DIdc;
    }
    
    return;
}

//==================================================================================================
// to pass on info to Grace
//==================================================================================================
void vars_PDE_def::update_Grace_info()
{
    Grace_DT_Tg_shift_tot=Get_DT_Tg_shift_tot();
    Grace_DTg_Tg_eff_N=Get_DTg_Tg_eff_N();
    Grace_Tg_Tz=Get_Tg_Tz();
    Grace_Tg_Tin=Get_Tg()/Get_Tg_rho_in()/(1.0+this->z);
    Grace_Teq_fac=Get_Tg()/Get_Tz();
}

//==============================================================================================
// interpolation functions (used in large energy release case)
//==============================================================================================
double vars_PDE_def::calc_tz(double z)
{
    if(inputs.derived.mem_tz==-19) return cosm->t(z);

    if(z<inputs.derived.zu && z>inputs.derived.zl)
        return exp(calc_spline_JC(log(z), inputs.derived.mem_tz, "vars_PDE_def::tz"));

    return cosm->t(z);
}

double vars_PDE_def::calc_Hz(double z)
{
    if(inputs.derived.mem_DH_H==-19) return cosm->H(z);

    if(z<inputs.derived.zu && z>inputs.derived.zl)
        return exp(calc_spline_JC(log(z), inputs.derived.mem_DH_H, "vars_PDE_def::Hz"));

    return cosm->H(z);

//    double DH_H=0.0;
//    if(z<inputs.derived.zu && z>inputs.derived.zl)
//        DH_H=calc_spline_JC(log(z), inputs.derived.mem_DH_H, "vars_PDE_def::Hz");
//
//    return cosm->H(z)*(1.0+DH_H);
}


//==================================================================================================
//==================================================================================================
