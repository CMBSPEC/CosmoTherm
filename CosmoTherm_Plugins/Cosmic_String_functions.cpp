//==================================================================================================
// cosmic string functions [add Bryce Cyr and JC]
//==================================================================================================
void output_cosmic_string_analytics(string path, Cosmos &cosm)
{
    create_directory_if_it_does_not_exist(path, 1);
    
    string fname=path+"./Cosmic_String_outputs.dat";
    ofstream ofile(fname.c_str());
    ofile.precision(8);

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
        double norm = 1.0e+9;       // == I/[Gamma^(3/2) Gmu]
        double alpha_cs=0.1;
        double Gamma_gamma=10.0;
        double dt_dz_GeV=dt_dz/const_hbar_GeV;
        double G=1.0e-38;           // GeV^-2
        double TCMB_GeV=cosm.Get_T_CMB0_eV()/1.0e+9;
        double rho_CMB_0=PI2/15.0*pow(TCMB_GeV, 4);
        
        // here G31_Int_pl == Pi^4/15
        double coefficient=(2.0/3.0)*alpha_cs*Gamma_gamma/sqrt(G)/rho_CMB_0;
        double Qdot_rhoCMB=- norm * coefficient * dt_dz_GeV/pow(tcos/const_hbar_GeV, 3)/pow((1.0+z), 4);
        
        if(z<=z_eq)
        {
            double t_eq=cosm.t(z_eq);
            Qdot_rhoCMB *= sqrt(t_eq/tcos);
        }

        ofile << z << " " << Qdot_rhoCMB << " " << Qdot_rhoCMB/(-dt_dz_GeV)*tcos << endl;
    }

    ofile.close();

    return;
}


//==================================================================================================
//==================================================================================================
