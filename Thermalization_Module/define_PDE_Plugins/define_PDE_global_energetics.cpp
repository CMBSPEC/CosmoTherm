//==================================================================================================
//
// to compute solution for total energetics of the problem
//
//==================================================================================================
void fcn_jac_energy(int *neq, double *z, double *y, double *f, int col, void *p)
{
    vars_PDE_def &DEF=*(vars_PDE_def *)p;

    f[0]=f[1]=f[2]=f[3]=f[4]=f[5]=0.0;
        
    double zn= *z, z3=pow(1.0+zn, 3), z4=pow(1.0+zn, 4);

    double rho_x =y[0]*z3; // y[0]==a^3 rho_x
    double Drho_g=y[1]*z4; // y[1]==a^4 Drho_g
    double Drho  =y[2];    // y[2]==rho-1; rho=Te/Tg

    DEF.update_densities_cosm(zn);
    DEF.update_temperatures(zn, Drho);

    double rho_g=compute_rho_g(DEF.Tg)+Drho_g;
    
    double rho_tot_0=DEF.cosm->rho_tot(zn);
    double rho_tot=rho_tot_0+const_me_gr*(rho_x+Drho_g);
    double Hubble_tot=sqrt(8.0*PI*const_G*rho_tot/3.0);

    //==============================================================================================
    // switching back to using the standard Hubble background [JC]
    //==============================================================================================
    double qfac=1.0;
    double Hfac=0.0;
    Hubble_tot=DEF.Hz;

    //==============================================================================================
    // This to include the change in Hubble
    //==============================================================================================
//    double qfac=1.0;
//    double Hfac=1.0;

    double dz_dt  =-Hubble_tot*(1.0+zn);
    double dz_dt_0=-DEF.Hz    *(1.0+zn);

    //==============================================================================================
    // parameters for decaying particle solutions
    //----------------------------------------------------------------------------------------------
    // TODO: should really decouple the stimulated decay etc computation from the
    // TODO: standard background computation. Not required but in one runmode [JC]
    //==============================================================================================
    double Gamma_X=DEF.inputs.initial.Gamma_dec;
    double xav=DEF.inputs.initial.x_dec/(1.0+zn);
    double ninj=(xav==0.0 ? 0.0 : exp(-xav)/one_minus_exp_mx(xav)); // fixes nan in computation [JC]
    double dlnrhofac=G21_Int_pl/G31_Int_pl * xav * Gamma_X/dz_dt * exp(-pow((1.0+zn)/1.98e+6, 2.5));

    if(col==-1)
    {
        //==========================================================================================
        // heating because of energy injection (here only Xp, NH, etc are needed in DEF)
        //==========================================================================================
        double Qdot=qfac*compute_heating_term(zn, DEF, DEF.alpha_h, DEF.Th_g);

        f[0]+=-Qdot*DEF.alpha_h*DEF.Th_g/z3;
        f[2]+= Qdot;
        
        //==========================================================================================
        // Compton term
        //==========================================================================================
        double Ge=-4.0*rho_g*DEF.dtau_C_dt*DEF.Th_g*Drho;
        
        f[1]+=-Ge/z4;
        f[2]+= Ge/(DEF.alpha_h*DEF.Th_g);
        
        //==========================================================================================
        // Hubble term
        //==========================================================================================
        if(DEF.inputs.initial.include_Hubble) f[2]+=-Hubble_tot*(1.0+Drho);

        //==========================================================================================
        // convert to redshift
        //==========================================================================================
        for(int i=0; i<3; i++) f[i]/=dz_dt;        

        //==========================================================================================
        // heating from the dissipation of acoustic modes (already dQ/dz except for sign!!!)
        //==========================================================================================
        double Sav=source_Sac_ptr(zn);
        f[1]+=-4.0*rho_g*Sav/z4;        

        //==========================================================================================
        // decaying particle solutions (this is done at background level)
        //==========================================================================================
        // compute ln NX a^3 without and with CMB stimulated decay
        f[3]=-Gamma_X/dz_dt_0;                 // standard free decay
        f[4]=-Gamma_X/dz_dt_0*(1.0+2.0*ninj);  // including stimulated decay

        // compute total ln Drho a^4 for finj == 1
        f[5] = dlnrhofac;
        // stimulated terms or not
        f[5]*= (DEF.inputs.initial.pi_stim ? (1.0+2.0*ninj) * exp(y[4]) : exp(y[3]));
    }
    else
    {
        if(col==0)
        {
            //======================================================================================
            // heating because of energy injection (here only Xp, NH, etc are needed in DEF)
            //======================================================================================
            double Qdot=qfac*compute_heating_term(zn, DEF, DEF.alpha_h, DEF.Th_g);
            
            f[0]+=-Qdot*DEF.alpha_h*DEF.Th_g/z3;
            f[2]+= Qdot;
            
            //======================================================================================
            // Compton term
            //======================================================================================
            double Ge=-4.0*rho_g*DEF.dtau_C_dt*DEF.Th_g*Drho;
            
            f[1]+=-Ge/z4;
            f[2]+= Ge/(DEF.alpha_h*DEF.Th_g);
            
            //======================================================================================
            // convert to redshift
            //======================================================================================
            double dH_dyX=-0.5*const_me_gr*z3/dz_dt/rho_tot*Hfac;

            for(int i=0; i<3; i++) f[i]*=dH_dyX;
        }
        
        else if(col==1)
        {
            double dH_dyg=-0.5*const_me_gr*z4/dz_dt/rho_tot*Hfac;

            //======================================================================================
            // heating because of energy injection (here only Xp, NH, etc are needed in DEF)
            //======================================================================================
            double Qdot=qfac*compute_heating_term(zn, DEF, DEF.alpha_h, DEF.Th_g);
            
            f[0]+=-Qdot*DEF.alpha_h*DEF.Th_g/z3*dH_dyg;
            f[2]+= Qdot*dH_dyg;
            
            //======================================================================================
            // Compton term
            //======================================================================================
            double Ge=-4.0*Drho_g*DEF.dtau_C_dt*DEF.Th_g*Drho;
            double dGe_dy_g=-4.0*z4*DEF.dtau_C_dt*DEF.Th_g*Drho;
            double dGe_H_drho_g=dGe_dy_g/dz_dt+Ge*dH_dyg;
            
            f[1]+=-dGe_H_drho_g/z4;
            f[2]+= dGe_H_drho_g/(DEF.alpha_h*DEF.Th_g);

            //======================================================================================
            // heating from the dissipation of acoustic modes (already dQ/dz except for sign!!!)
            //======================================================================================
            double Sav=source_Sac_ptr(zn);
            f[1]+=-4.0*Drho_g*Sav/z4;
        }
        
        else if(col==2)
        {
            //======================================================================================
            // Compton term
            //======================================================================================
            double dGe_drho_e=-4.0*rho_g*DEF.dtau_C_dt*DEF.Th_g;
            
            f[1]+=-dGe_drho_e/z4;
            f[2]+= dGe_drho_e/(DEF.alpha_h*DEF.Th_g);
            
            //======================================================================================
            // Hubble term
            //======================================================================================
            if(DEF.inputs.initial.include_Hubble) f[2]+=-Hubble_tot;

            //======================================================================================
            // convert to redshift
            //======================================================================================
            for(int i=0; i<3; i++) f[i]/=dz_dt;        
        }

        else if(col==3)
        {
            // compute total ln Drho a^4 for finj == 1
            f[5] = dlnrhofac;
            // stimulated terms or not
            f[5]*= (DEF.inputs.initial.pi_stim ? 0.0 : exp(y[3]));
        }

        else if(col==4)
        {
            // compute total ln Drho a^4 for finj == 1
            f[5] = dlnrhofac;
            // stimulated terms or not
            f[5]*= (DEF.inputs.initial.pi_stim ? (1.0+2.0*ninj) * exp(y[4]) : 0.0);
        }
    }

    return;
}

//==================================================================================================
//
// Large energy release setup
//
//==================================================================================================
void fcn_jac_large_energy(int *neq, double *z, double *y, double *f, int col, void *p)
{
    bool include_hubble_change=0;

    vars_PDE_def &DEF=*(vars_PDE_def *)p;

    f[0]=f[1]=0.0;

    double zn= *z, z3=pow(1.0+zn, 3), z4=pow(1.0+zn, 4);

    double rho_X =y[0]*z3; // y[0]==a^3 rho_X  [ in g/cm^3 ]
    double Drho_g=y[1]*z4; // y[1]==a^4 Drho_g [ in g/cm^3 ]

    DEF.update_densities_cosm(zn);
    DEF.update_temperatures(zn, 0.0);

    double rho_g_ref=compute_rho_g(DEF.Tg)*const_me_gr;  // reference CMB in g/cm^3
    double rho_CMB  =DEF.cosm->rho_g_g_cm3(zn);          // standard background CMB in g/cm^3
    double rho_g    =rho_g_ref+Drho_g;                   // total photon energy density in g/cm^3

    double rho_tot_0=DEF.cosm->rho_tot(zn);              // background density in g/cm^3
    double rho_tot=rho_tot_0+rho_X+rho_g-rho_CMB;
    double Hloc =(include_hubble_change ? sqrt(8.0*PI*const_G*rho_tot/3.0) : DEF.Hz);
    double dz_dt=-Hloc*(1.0+zn);

//    cout << " z= " << zn << " " << rho_CMB << " " << Drho_g << " " << Drho_g/rho_CMB << endl;
//    cout << " " << rho_tot_0 << " " << rho_CMB << " " << rho_X << endl;
//    cout << " " << sqrt(8.0*PI*const_G*rho_tot/3.0) << " " << DEF.Hz << " " << DEF.inputs.derived.Gamma_X << endl;
//    wait_f_r();
//    cout << rho_X << " " << Drho_g << " " << DEF.inputs.derived.Gamma_X << endl;
//    cout << rho_X+rho_g-rho_CMB << " rho_tot = " << rho_tot << endl;
//    cout << rho_g_ref - rho_CMB << " rho_g-rho_CMB_0 = " << rho_g-rho_CMB << " " << rho_CMB << endl;

    //==============================================================================================
    // parameters for decaying particle solutions
    //----------------------------------------------------------------------------------------------
    double Gamma_X=DEF.inputs.derived.Gamma_X; // TODO: better explicitly use given lifetime
                                               // TODO: (independent of Hubble conversion)
    double Qdot=Gamma_X*y[0];

    if(col==-1)
    {
        f[0]+=-Qdot;
        f[1]+= Qdot/(1.0+zn);
    }
    else
    {
        if(col==0)
        {
            f[0]+=-Gamma_X;
            f[1]+= Gamma_X/(1.0+zn);

            //======================================================================================
            // include redshifting derivative if activated
            //======================================================================================
            if(include_hubble_change)
            {
                double dH_dyX=-0.5*z3/rho_tot;
                f[0]+=-Qdot*dH_dyX;
                f[1]+= Qdot*dH_dyX/(1.0+zn);
            }
        }
        else if(col==1)
        {
            //======================================================================================
            // include redshifting derivative if activated
            //======================================================================================
            if(include_hubble_change)
            {
                double dH_dyg=-0.5*z4/rho_tot;
                f[0]+=-Qdot*dH_dyg;
                f[1]+= Qdot*dH_dyg/(1.0+zn);
            }
        }
    }

    //==========================================================================================
    // convert to redshift
    //==========================================================================================
    for(int i=0; i<2; i++) f[i]/=dz_dt;

    return;
}

//==================================================================================================
//==================================================================================================
