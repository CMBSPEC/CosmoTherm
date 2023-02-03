//==================================================================================================
// cosmic string functions [add Bryce Cyr and JC]
//==================================================================================================
void output_cosmic_string_analytics(string path, Cosmos &cosm)
{
    create_directory_if_it_does_not_exist(path, 1);

    string fname=path+"./Cosmic_String_outputs.dat";
    ofstream ofile(fname.c_str());
    ofile.precision(8);

    // Initializes grid. init_xarr(starting redshift, end redshift, vector to initizalize
    // number of gridpoints, 1 = log-log (= 0 linear, 2 for log-linear), messflag). in routines.cpp
    vector<double> zarr;
    init_xarr(1.0e+1, 1.0e+7, zarr, 500, 1, 0);

    for(int i=0; i<(int)zarr.size(); i++)
    {
        double z=zarr[i];

        // SI units
        double tcos=cosm.t(z);
        double z_eq=cosm.get_z_eq();
        double dt_dz=cosm.dt_dz(z);

        // particle physics units
        double norm = 1.0e+11;       // == I/[Gamma^(3/2) Gmu]
        double alpha_cs=0.18;
        double Gamma_gamma=10.0;
        double dt_dz_GeV=dt_dz/const_hbar_GeV;
        double TCMB_GeV=cosm.Get_T_CMB0_eV()/1.0e+9;
        double rho_CMB_0=PI2/15.0*pow(TCMB_GeV, 4);


        // here G31_Int_pl == Pi^4/15
        double coefficient=(2.0/3.0)*alpha_cs*Gamma_gamma/sqrt(const_G_GeV)/rho_CMB_0;
        double Qdot_rhoCMB=- norm * coefficient * dt_dz_GeV/pow(tcos/const_hbar_GeV, 3)/pow((1.0+z), 4);



        // here G21_Int_pl == 2 \zeta(3)
        double Nnorm = 1.0e+8;      // == I*Gamma^{1/3}/Gmu^{1/6} (whats a good value?)
        // Note: Nnorm and norm are both normalized to I == 1.2 10^5 GeV and Gmu = 1.5 10^-11
        double NGammaApprox = 0.843876;   // == \Gamma(2/3)*\Gamma(7/6)*\Gamma(7/3)/\sqrt(pi)
        double Ncmb_0 = pow(TCMB_GeV, 3)*G21_Int_pl/PI2;
        double xmin = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5)*pow(1.0+pow((1.0+z)/3.8e+5, -2.344), 0.5);

        double Ncoefficient = (1.0/3.0)*NGammaApprox*alpha_cs*Gamma_gamma*pow(TCMB_GeV, -2.0/3.0)*pow(Ncmb_0, -1.0);
        double Ndot_NCMB =- norm*Nnorm * Ncoefficient * pow(xmin, -2.0/3.0) * pow(tcos/const_hbar_GeV, -8.0/3.0) * pow(1.0+z, -2.0/3.0) * dt_dz_GeV * pow((1.0+z), -3.0);

        if(z<=z_eq)
        {
            double t_eq=cosm.t(z_eq);
            Qdot_rhoCMB *= sqrt(t_eq/tcos);

            Ndot_NCMB *= sqrt(t_eq/tcos);
        }
        // Below, multiplying by 1+z gives us dQ/dln(z)
        ofile << z << " " << Qdot_rhoCMB*(1+z) << " " << Ndot_NCMB*(1+z) << endl;
    }

    ofile.close();

    return;
}


//==================================================================================================
//==================================================================================================
