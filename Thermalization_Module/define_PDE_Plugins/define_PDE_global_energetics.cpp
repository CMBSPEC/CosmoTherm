//==================================================================================================
//
// to compute solution for total energetics of the problem
//
//==================================================================================================
// 22/07/2021: removed possibility to treat changes to Hubble in 'void fcn_jac_energy(...)'.
//             We have new version for large distortions below. [JC]
//
//==================================================================================================
void fcn_jac_energy(int *neq, double *z, double *y, double *f, int col, void *p)
{
    vars_PDE_def &DEF=*(vars_PDE_def *)p;

    f[0]=f[1]=f[2]=f[3]=f[4]=f[5]=0.0;

    double zn= *z, z3=pow(1.0+zn, 3), z4=pow(1.0+zn, 4);

    double Drho_g=y[1]*z4; // y[1]==a^4 Drho_g
    double Drho  =y[2];    // y[2]==rho-1; rho=Te/Tg

    DEF.update_densities_cosm(zn);
    DEF.update_temperatures(zn, Drho);

    double rho_g=compute_rho_g(DEF.Tg)+Drho_g;
    double dz_dt=-DEF.Hz*(1.0+zn);

    // TODO: remove
    // Third argument here is ymin = omega / omega_c. Not sure what good value to use
    //cout << "Zeta_rho = " << DEF.inputs.derived.zeta_rho_CS << endl;
    //cout << "Zeta_N = " << DEF.inputs.derived.zeta_N_CS << endl;
    //cout << 1.0e+2*dimLess_compute_Drho_rho_cosmic_string(DEF, 1.0e+2, 1.0e-10) << endl;
    //cout << 1.0e+3*dimLess_compute_Drho_rho_cosmic_string(DEF, 1.0e+3, 1.0e-10) << endl;
    //cout << 1.0e+4*dimLess_compute_Drho_rho_cosmic_string(DEF, 1.0e+4, 1.0e-10) << endl;
    //cout << 1.0e+5*dimLess_compute_Drho_rho_cosmic_string(DEF, 1.0e+5, 1.0e-10) << endl;
    //cout << 1.0e+6*dimLess_compute_Drho_rho_cosmic_string(DEF, 1.0e+6, 1.0e-10) << endl;
    //cout << "Number Densities" << endl;
    //cout << 1.0e+2*dimLess_compute_DN_N_cosmic_string(DEF, 1.0e+2) << endl;
    //cout << 1.0e+3*dimLess_compute_DN_N_cosmic_string(DEF, 1.0e+3) << endl;
    //cout << 1.0e+4*dimLess_compute_DN_N_cosmic_string(DEF, 1.0e+4) << endl;
    //cout << 1.0e+5*dimLess_compute_DN_N_cosmic_string(DEF, 1.0e+5) << endl;
    //cout << 1.0e+6*dimLess_compute_DN_N_cosmic_string(DEF, 1.0e+6) << endl;

    //exit(1);

    //==============================================================================================
    // parameters for decaying particle solutions with stimulated decay if activated [BB, JC]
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
        double Qdot=compute_heating_term(zn, DEF, DEF.CV, DEF.Th_g);

        f[0]+=-Qdot*DEF.CV*DEF.Th_g/z3;
        f[2]+= Qdot;

        //==========================================================================================
        // Compton term
        //==========================================================================================
        double Ge=-4.0*rho_g*DEF.dtau_C_dt*DEF.Th_g*Drho;

        f[1]+=-Ge/z4;
        f[2]+= Ge/(DEF.CV*DEF.Th_g);

        //==========================================================================================
        // Hubble term
        //==========================================================================================
        if(DEF.inputs.initial.include_Hubble) f[2]+=-DEF.Hz*(1.0+Drho);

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
        f[3]=-Gamma_X/dz_dt;                 // standard free decay
        f[4]=-Gamma_X/dz_dt*(1.0+2.0*ninj);  // including stimulated decay

        // compute total ln Drho a^4 for finj == 1
        f[5] = dlnrhofac;
        // stimulated terms or not
        f[5]*= (DEF.inputs.initial.pi_stim ? (1.0+2.0*ninj) * exp(y[4]) : exp(y[3]));
    }
    else
    {
        if(col==0){}

        else if(col==1)
        {
            //======================================================================================
            // Compton term
            //======================================================================================
            double dGe_dy_g=-4.0*z4*DEF.dtau_C_dt*DEF.Th_g*Drho;
            double dGe_H_drho_g=dGe_dy_g/dz_dt;

            f[1]+=-dGe_H_drho_g/z4;
            f[2]+= dGe_H_drho_g/(DEF.CV*DEF.Th_g);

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
            f[2]+= dGe_drho_e/(DEF.CV*DEF.Th_g);

            //======================================================================================
            // Hubble term
            //======================================================================================
            if(DEF.inputs.initial.include_Hubble) f[2]+=-DEF.Hz;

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
double compute_DH_H(double zn, const double *y, const vars_PDE_def &DEF, int i)
{
    if(!DEF.inputs.initial.include_hubble_change) return 0.0;

    double z3=pow(1.0+zn, 3), z4=pow(1.0+zn, 4);
    double rho_X =y[0]*z3;                               // y[0]==a^3 rho_X  [ in g/cm^3 ]
    double Drho_g=y[1]*z4;                               // y[1]==a^4 Drho_g [ in g/cm^3 ]

    double rho_g_ref=compute_rho_g(DEF.Tg)*const_me_gr;  // reference CMB in g/cm^3
    double rho_CMB  =DEF.cosm->rho_g_g_cm3(zn);          // standard background CMB in g/cm^3
    double rho_g    =rho_g_ref+Drho_g;                   // total photon energy density in g/cm^3

    double rho_tot_0=DEF.cosm->rho_tot(zn);              // background density in g/cm^3
    double rho_tot  =rho_tot_0+rho_X+rho_g-rho_CMB;
    double Hloc     =sqrt(8.0*PI*const_G*rho_tot/3.0);

    //    cout << " z= " << zn << " " << rho_CMB << " " << Drho_g << " " << Drho_g/rho_CMB << endl;
    //    cout << " " << rho_tot_0 << " " << rho_CMB << " " << rho_X << endl;
    //    cout << " " << sqrt(8.0*PI*const_G*rho_tot/3.0) << " " << DEF.Hz << endl;
    //    cout << rho_X << " " << Drho_g << " " << DEF.inputs.derived.Gamma_X << endl;
    //    cout << rho_X+rho_g-rho_CMB << " rho_tot = " << rho_tot << endl;
    //    cout << rho_g_ref - rho_CMB << " rho_g-rho_CMB_0 = " << rho_g-rho_CMB << " " << rho_CMB << endl;

    if(i==0) return 0.5*Hloc/DEF.Hz * z3/rho_tot;
    if(i==1) return 0.5*Hloc/DEF.Hz * z4/rho_tot;

    return Hloc/DEF.Hz-1.0;
}

//==================================================================================================
void fcn_jac_large_energy(int *neq, double *z, double *y, double *f, int col, void *p)
{
    vars_PDE_def &DEF=*(vars_PDE_def *)p;

    f[0]=f[1]=f[2]=f[3]=0.0;

    double zn=*z;

    DEF.update_densities_cosm(zn);
    DEF.update_temperatures(zn, 0.0);

    //double rho_tot;
    double DH_H=compute_DH_H(zn, y, DEF), Hloc=DEF.Hz*(1.0+y[3]);
    double dz_dt=-Hloc*(1.0+zn);

    //----------------------------------------------------------------------------------------------
    // parameters for decaying particle solutions
    //----------------------------------------------------------------------------------------------
    double Gamma_X=DEF.inputs.derived.Gamma_X;
    double Qdot=Gamma_X*y[0];

    // here all dy/dt functions
    if(col==-1)
    {
        f[0]=-Qdot;
        f[1]= Qdot/(1.0+zn);
        f[2]= 1.0;
        f[3]= y[3]-DH_H;
    }
    else
    {
        if(col==0)
        {
            f[0]=-Gamma_X;
            f[1]= Gamma_X/(1.0+zn);
            f[3]=-compute_DH_H(zn, y, DEF, 0);
        }
        else if(col==1)
        {
            f[3]=-compute_DH_H(zn, y, DEF, 1);
        }
        else if(col==2){}
        else if(col==3) // y[3]==DH_H
        {
            double dfdDH_H=(DEF.inputs.initial.include_hubble_change ? -1.0/(1.0+y[3]) : 0.0);
            f[0]=-Qdot * dfdDH_H;
            f[1]= Qdot/(1.0+zn) * dfdDH_H;
            f[2]= 1.0 * dfdDH_H;
            f[3]= 1.0;
        }
    }

    //==========================================================================================
    // convert to redshift for ODEs
    //==========================================================================================
    for(int i=0; i<3; i++) f[i]/=dz_dt;

    return;
}

//==================================================================================================
//==================================================================================================
