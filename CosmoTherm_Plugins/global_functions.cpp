//==================================================================================================
//
// global functions that are part of the main CosmoTherm setup and runmodes
//
//==================================================================================================
#include<iostream>
#include<string>
#include<Cosmos.h>
#include<global_variables.h>
#include<fstream>

using namespace std;

void print_message(string mess)
{
    cout << "\n ====================================================="
    << "===================================================== " << endl;
    cout << " || " << mess << endl;
    cout << " ====================================================="
    << "===================================================== " << endl << endl;

    return;
}

//==================================================================================================
void print_error(string mess)
{
    cerr << "\n #####################################################"
    << "##################################################### " << endl;
    cerr << " # ERROR: " << mess << endl;
    cerr << " #####################################################"
    << "##################################################### " << endl << endl;
    return;
}

//==================================================================================================
void write_info(const Parameters_from_initfile &p, Cosmos &cosmos,
                double mu, double y, double Drho_rho,
                double nS, double n_run)
{
    string filename=p.path+"info"+p.addname;

    cosmos.dump_cosmology(filename);

    ofstream ofile(filename.c_str(), ios_base::app);
    ofile.precision(6);

    ofile << endl;

    ofile << " mu= " << mu << "\n y= " << y << "\n Drho/rho= " << Drho_rho << endl;
    ofile << " nS= " << nS << "\n nrun= " << n_run << endl;

    ofile.close();

    return;
}

//==================================================================================================
// average visibility effects
//==================================================================================================
void output_Ne_visibility(string path, string addname, Cosmos &cosm)
{
    string fname=path+"./visibility_Ne_variations"+addname;
    ofstream ofile(fname.c_str());
    ofile.precision(8);

    int np=500;
    vector<double> zarr(np);
    init_xarr(100.0, 3.0e+3, &zarr[0], np, 1, 0);

    cout << "\n Computing visibility function with density fluctuations" << endl;

    ofile << "# Fb = " << cosm.Get_CosmoRF().Fb << " b = " << pow(cosm.Get_CosmoRF().sigma_b, 2) << endl;
    
    for(int k=0; k<np; k++)
    {
        double z=zarr[k];
        double g_ref=cosm.g_visi(z);
        double Dz_rs=cosm.r_s(z)/cosm.deta_dz(z)*1.0e-2;
        
        ofile << z << " "
              << cosm.Ne(z) << " " << cosm.Xe(z) << " "
              << cosm.r_s(z) << " " << cosm.eta(z) << " "
              << g_ref << " "
              //<< cosm.g_visi_e(z, 1100.0, 1.0e+0, 3.0) << " "
              //<< cosm.g_visi_e(z, 1100.0, 1.0e+1, 3.0) << " "
              //<< cosm.g_visi_e(z, 1100.0, 1.0e+2, 3.0) << " "
              //<< cosm.g_visi_e(z, 1100.0, 1.0e+2, 5.0) << " "
              << cosm.zeta_e(z, 1100.0, cosm.r_s(1100.0), 1.0) << " "
              << cosm.dtau_e_dz(z, 1100.0, cosm.r_s(1100.0), 0.0) << " "
              << cosm.Gammab_zeta_e(z, 1100.0, 1.0e+2, 3.0) << " "
              << cosm.dtau_e_dz(z, 1100.0, 1.0e+2, 3.0) << " "
              //
              << fabs(pow(cosm.dtau_C_dz(z), 2)*Dz_rs)/2.0 << " "
              << endl;

        //cout << zarr[k] << " "
        //     << cosm.Get_Lc_rs_sigma2(1100.0, 1.0e+1, 3.0) << " "
        //     << cosm.Get_Lc_rs_sigma2(1100.0, 1.0e+2, 3.0) << " "
        //     << cosm.Get_Lc_rs_sigma2(1100.0, 1.0e+2, 5.0) << " "
        //     << cosm.r_s(1100.0)/const_Mpc << endl;
    }

    zarr.clear();
    ofile.close();

    cout << " Done. " << endl << endl;

    return;
}

//==================================================================================================
//==================================================================================================
