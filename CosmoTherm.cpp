//==================================================================================================
//
// This code is supposed to compute the thermalization problem after some energy injection in the
// early universe. Different runmodes are available for DM annihilation, decaying particles,
// single energy injection.
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June 2011
// last modification: Dec 2017
//
//==================================================================================================
// 11/02/2018 moved some of the global CosmoTherm function to files in CosmoTherm_Plugins [JC]
// 04/12/2017 updated cosmology object, Recfast++ and physical constants file
// 19/12/2013 added runmode for Greens function of frequency injection

//==================================================================================================
// Standards
//==================================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>
//#include <tuple>
#ifdef OPENMP_ACTIVATED
#include <omp.h>
#endif

//==================================================================================================
// required libs
//==================================================================================================
#include "routines.h"
#include "parser.h"
#include "Cosmos.h"
#include "Anisotropies.h"
#include "GW_evolution.h"
#include "Integration_routines.h"
#include "Anisotropies_ancillary_functions.h"
#include <gsl/gsl_sort_double.h>

#define CosmoThermVersion "CosmoTherm v1.5"

double const_HI_A2s_1s = const_HI_A2s_1s_0;                         // initial setting of the values
double const_sigT      = const_sigT_0;
double const_HeI_A2s_1s = const_HeI_A2s_1s_0;

//==================================================================================================
// Thermalization problem setup
//==================================================================================================
#include "Solve_PDE.h"

//==================================================================================================
// namespaces
//==================================================================================================
using namespace std;

//==================================================================================================
// these are several Module (i.e. plugin) that are directly loaded when compiling. If there are
// changes to these files one should usually type "make clean" before "make"
//==================================================================================================
#include "global_variables.h"
#include "./CosmoTherm_Plugins/global_variables.cpp"
#include "./CosmoTherm_Plugins/global_functions.cpp"
#include "./CosmoTherm_Plugins/initial_setup.cpp"
#include "./CosmoTherm_Plugins/functions_Aniso_runmodes.cpp"
#include "./CosmoTherm_Plugins/Cooling_and_absorption_regimes.cpp"

Cosmos cosmos;
Parameters_from_initfile parameters;

//==================================================================================================
//
// Available heating modes (i.e., Mechanisms) with parameters set below
//
//==================================================================================================
//
//    heating_mode==0: no extra heating;
//    heating_mode==1: DM annihilation;
//    heating_mode==2: decaying particles;
//    heating_mode==3: quasi-instantaneous injection (Gaussian in cosmic time or redshift)
//    heating_mode==4: damping of acoustic waves;
//    heating_mode==5: tabulated energy injection history
//    heating_mode==6: const mu=1.4 Drho/rho at zi
//    heating_mode==7: photon injection [following C2015]
//
//==================================================================================================
void run_CosmoTherm_default(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    if(pars.verbosity>=0) print_message(" Starting thermalization computation");

    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    //===================================================================================
    //
    // heating modes 0-7
    //
    //===================================================================================
    int heating_mode=SPDE_pars.def_PDE_vars.heating_mode;

    if(heating_mode<=7)
    {
        SPDE_pars.RP.No_careful_initial_part();  // Do not run extra finely at the beginning
        //SPDE_pars.RP.Do_careful_initial_part();  // Do extra finely at the beginning

        SPDE_pars.RP.No_temperature_shift();
        //SPDE_pars.RP.Do_temperature_shift();

        SPDE_pars.RP.Do_overshooting();
        //SPDE_pars.RP.No_overshooting();

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm);
    }
    else throw_error("CosmoTherm", "runmode not defined", 1);

    return;
}

//==================================================================================================
//
// run-mode to compute distortion visibilities (including large release cases) [added SKA&JC]
//
//==================================================================================================
void compute_visibility(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    //===============================================================================
    // settings for various cases
    //===============================================================================
    if(pars.Vis.scenario=="decay") SPDE_pars.def_PDE_vars.heating_mode=2;
    else if(pars.Vis.scenario=="delta-t")
    {
        SPDE_pars.def_PDE_vars.heating_mode=3;
        SPDE_pars.def_PDE_vars.variable="time";
    }
    else if(pars.Vis.scenario=="delta-z")
    {
        SPDE_pars.def_PDE_vars.heating_mode=3;
        SPDE_pars.def_PDE_vars.variable="redshift";
    }
    else if(pars.Vis.scenario=="const-mu") SPDE_pars.def_PDE_vars.heating_mode=6;
    else throw_error("compute_visibility", "please choose a valid scenario", 1);

    //===============================================================================
    // solver settings
    //===============================================================================
    if(pars.Vis.scenario=="decay") SPDE_pars.RP.No_careful_initial_part();
    else SPDE_pars.RP.Do_careful_initial_part();

    SPDE_pars.RP.Do_temperature_shift();
    SPDE_pars.RP.No_overshooting();
    SPDE_pars.RP.eps_thresh=0.75;            // it turns out to be very important at high z
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.ze=pars.Vis.zend;

    //===============================================================================
    int nzp=pars.Vis.nz;
    vector<double> zv_arr(nzp);
    init_xarr(pars.Vis.zlow, pars.Vis.zup, &zv_arr[0], nzp, 1, 0);

    string name=pars.path+"visibility."+pars.Vis.scenario+pars.addname;
    ofstream ofile(name.c_str());
    ofile.precision(10);

    //===============================================================================
    double start_fac=1.0;
    if(pars.Vis.scenario=="decay") start_fac=3.0;
    else if(pars.Vis.scenario=="delta-t") start_fac=1.1;
    else if(pars.Vis.scenario=="delta-z") start_fac=1.01;

    ofile << "# using Drho/rho = " << pars.Vis.Drho_rho << " ze = " << SPDE_pars.ze << endl;

    if(pars.Vis.scenario=="decay") ofile << "# z_X | Gamma_X | t_X | f_X ";
    else if(pars.Vis.scenario=="const-mu") ofile << "# z_mu | Jmu ";
    else ofile << "# z_h | f_h ";

    // common to all cases
    ofile << "| Drho_rho_d | Jd | Tg_Tz | Te_Tg " << endl;

    //===============================================================================
    // output spectral distortion visibility function
    //===============================================================================
    for(int i_hl=0; i_hl<nzp; i_hl++)
    {
        std::ostringstream str;
        vector<Results_Data> results;

        ofile << scientific << zv_arr[i_hl] << " ";

        if(pars.Vis.scenario=="decay")
        {
            SPDE_pars.def_PDE_vars.z_X=           zv_arr[i_hl];
            SPDE_pars.zs              = max(1.0e+7, start_fac*zv_arr[i_hl]);
            SPDE_pars.addname=".z_X_"+int_to_string(i_hl, 3)+pars.addname;
            SPDE_pars.def_PDE_vars.f_X=SPDE_pars.def_PDE_vars.z_X;
            SPDE_pars.def_PDE_vars.Drho_rho=pars.Vis.Drho_rho;
            double Gamma_dec=1.0/cosm.t(SPDE_pars.def_PDE_vars.z_X);

            str << " Entering run for z_X = " << zv_arr[i_hl]
                << " with Drho/rho = " << SPDE_pars.def_PDE_vars.Drho_rho;
            ofile << Gamma_dec << " " << 1.0/Gamma_dec << " ";
        }
        else if(pars.Vis.scenario=="const-mu")
        {
            SPDE_pars.def_PDE_vars.mu_in=1.401*pars.Vis.Drho_rho;
            SPDE_pars.zs                = zv_arr[i_hl];
            SPDE_pars.addname=".z_mu_"+int_to_string(i_hl, 3)+pars.addname;

            str << " Entering run for z_mu = " << zv_arr[i_hl]
                << " with mu_in = " << SPDE_pars.def_PDE_vars.mu_in;
        }
        else
        {
            SPDE_pars.def_PDE_vars.z_h=           zv_arr[i_hl];
            SPDE_pars.zs              = start_fac*zv_arr[i_hl];
            SPDE_pars.addname=".z_h_"+int_to_string(i_hl, 3)+pars.addname;

            SPDE_pars.def_PDE_vars.f_h= pars.Vis.Drho_rho;

            str << " Entering run for z_h = " << zv_arr[i_hl]
                << " with f_h = " << SPDE_pars.def_PDE_vars.f_h;
            ofile << SPDE_pars.def_PDE_vars.f_h << " ";
        }

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        print_message(str.str());

        Solve_Thermalization_Problem(SPDE_pars, cosm, results);

        for(int k=0; k<(int)results.size(); k++)
        {
            cout << " Energy visibility for solver-mode " << results[k].solver_mode
                 << " at ze = " << SPDE_pars.ze << " is " << results[k].Jd << endl;

            if(pars.Vis.scenario=="decay") ofile << results[k].f_X << " ";
            if(pars.Vis.scenario=="const-mu") ofile << results[k].Jmu << " ";

            ofile << results[k].Drho_rho_d << " "
                  //<< results[k].Jd << " "
                  // use corrected total energy since zstart was set to avoid long loss period
                  << results[k].Drho_rho_d/pars.Vis.Drho_rho << " "
                  << results[k].Tg_Tz << " "
                  << results[k].Te_Tg << " ";
        }

        cout << endl;
        ofile << endl;

        // check how small mu is and exit is very small...
        if(results[0].Drho_rho_d/pars.Vis.Drho_rho<=1.0e-12) break;
    }

    ofile.close();

    return;
}

//==================================================================================================
//
// do delta-function energy injections [added 06.04.2013 and modified 22.03.2021]
//
//==================================================================================================
// for details see https://arxiv.org/pdf/1304.6120
//--------------------------------------------------------------------------------------------------
void compute_Greens_function_z(const Parameters_from_initfile &pars, Cosmos &cosm)
{
    if(pars.verbosity>=0)
        print_message(" Starting thermalization computation for heating Greens function");

    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    SPDE_pars.RP.Do_careful_initial_part();
    SPDE_pars.RP.Do_temperature_shift();
    SPDE_pars.RP.No_overshooting();

    SPDE_pars.def_PDE_vars.heating_mode=3;   // single energy injections in z
    SPDE_pars.def_PDE_vars.variable="redshift";
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.ze=pars.Greens.zend;
    SPDE_pars.zlate=0.0;                     // do not use late solver
    SPDE_pars.Greens_outputs="Greens";

    int nzp=pars.Greens.nz;
    vector<double> zsarr(nzp);
    init_xarr(pars.Greens.zlow, pars.Greens.zup, &zsarr[0], nzp, 1, 0);

    for(int k=0; k<nzp; k++)
    {
        SPDE_pars.ze=pars.Greens.zend;
        SPDE_pars.zs=zsarr[k]*1.02; // start heating a bit before injection redshift
        SPDE_pars.def_PDE_vars.z_h=zsarr[k];             // heating redshift
        SPDE_pars.def_PDE_vars.f_h=pars.Greens.Drho_rho; // total energy injection

        SPDE_pars.addname=".k_"+int_to_string(k, 3)+pars.addname;

        cout << " Greens run for z_h= " << SPDE_pars.def_PDE_vars.z_h << endl;

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm);
    }
}

//=======================================================================================
//
// do delta-function injection at various nu [added 19.12.2013]
//
//=======================================================================================
// for details see https://arxiv.org/pdf/1506.06582
//---------------------------------------------------------------------------------------
void compute_Greens_function_nu(const Parameters_from_initfile &pars,
                                Cosmos &cosm)
{
    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    SPDE_pars.def_PDE_vars.heating_mode=7;
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.def_PDE_vars.DN_N=-1.0e-8;
    SPDE_pars.ze=200.0;
    SPDE_pars.zlate=0.0;                     // do not use late solver
    SPDE_pars.Greens_outputs="Greens-nu";

    string addnm=pars.addname;

    //int nx0=10;
    //double x0arr[10]={0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0, 3.6, 5.0, 10.0};
    //string x0starr[10]={".x0_0.001", ".x0_0.005", ".x0_0.01", ".x0_0.05", ".x0_0.1",
    //                    ".x0_0.5", ".x0_1.0", ".x0_3.6", ".x0_5.0", ".x0_10.0"};

    int nx0=30;
    vector<double> x0arr;
    init_xarr(1.0e-3, 15.0, x0arr, nx0, 1, 0);

    ofstream ofile((pars.path+"visibility.xinj"+addnm).c_str());
    ofile.precision(16);

    // save initial values for x-range
    double xmin=SPDE_pars.xmin, xmax=SPDE_pars.xmax;

    for(int k=nx0-1; k>=0; k--)
    {
        Results_Data results;
        //string addnmk=x0starr[k]+addnm;
        SPDE_pars.addname="-"+int_to_string(k)+addnm;
        double xlow=xmin, xup=xmax;

        // to allow varying frequency range
        SPDE_pars.xmin=xlow;
        SPDE_pars.xmax=xup;
        SPDE_pars.def_PDE_vars.xinj=x0arr[k];

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm, results);

        ofile << scientific << x0arr[k] << " " << results.JN << " " << results.Jrho
                                        << " " << results.Jd << " " << results.JrhoN
                                        << " " << results.Jrho/results.JN
                                        << " " << 1.401*x0arr[k]*0.3702*results.Jd
                                        << endl;
    }

    ofile.close();
}

//=======================================================================================
//
// do delta-function injection at nu0 and various redshifts [added 19.12.2013]
//
//=======================================================================================
// for details see https://arxiv.org/pdf/1506.06582
//---------------------------------------------------------------------------------------
void compute_Greens_function_nu_z(const Parameters_from_initfile &pars,
                                  Cosmos &cosm)
{
    inputs_Solve_PDE SPDE_pars=pars.SPDE_pars;
    SPDE_pars.RP.Set_verbosity_PDE_Solver(pars.verbosity-1);

    SPDE_pars.def_PDE_vars.heating_mode=7;
    SPDE_pars.def_PDE_vars.include_Hubble=0; // no Hubble cooling included
    SPDE_pars.def_PDE_vars.DN_N=-1.0e-7;
    SPDE_pars.ze=200.0;
    SPDE_pars.zlate=0.0;                     // do not use late solver
    SPDE_pars.Greens_outputs="Greens-nu";

    string addnm=pars.addname;

    int nx0=14;
    double zarr[14]={5.0e+3, 1.0e+4, 2.0e+4, 3.0e+4, 4.0e+4, 5.0e+4,
                     6.0e+4, 7.0e+4, 8.0e+4, 9.0e+4, 1.0e+5, 1.5e+5,
                     2.0e+5, 3.0e+5};

    string zstarr[14]={".zi_5.0e+3", ".zi_1.0e+4", ".zi_2.0e+4", ".zi_3.0e+4",
                       ".zi_4.0e+4", ".zi_5.0e+4", ".zi_6.0e+4", ".zi_7.0e+4",
                       ".zi_8.0e+4", ".zi_9.0e+4", ".zi_1.0e+5", ".zi_1.5e+5",
                       ".zi_2.0e+5", ".zi_3.0e+5"};

    ofstream ofile((pars.path+"visibility.xinj"+addnm).c_str());
    ofile.precision(16);

    for(int k=0; k<nx0; k++)
    {
        Results_Data results;
        SPDE_pars.addname=zstarr[k]+addnm;
        SPDE_pars.zs=zarr[k];

        //===========================================================================
        // CosmoTherm call
        //===========================================================================
        Solve_Thermalization_Problem(SPDE_pars, cosm, results);

        ofile << scientific << zarr[k] << " " << results.JN << " " << results.Jrho
                                       << " " << results.Jd << " " << results.JrhoN
                                       << " " << results.Jrho/results.JN
                                       << endl;
    }

    ofile.close();
}

//==================================================================================================
//
// main call of CosmoTherm. Here parameters and runmodes (several defined above) are handled.
//
//==================================================================================================
int main(int narg, char *args[])
{
    //=======================================================================================
    // System call to clear screen
    //=======================================================================================
    system("clear");

#ifdef OPENMP_ACTIVATED
    int numthreads=min(omp_get_max_threads(), 32);
    string str_numthreads=int_to_string(numthreads);
    system(("export OMP_NUM_THREADS="+str_numthreads).c_str());
    setenv("OMP_NUM_THREADS", str_numthreads.c_str(), true);
    omp_set_num_threads(numthreads);
#endif

    //=======================================================================================
    // preparing all arguments
    //=======================================================================================
    string filename=args[narg-1], ending;

    if(narg==2){}      // runs mode according to runfile settings
    else if(narg==3){} // obtaines mode from command line --> parameters.runmode below
    else throw_error("main", "Too many/few parameters");

    //=======================================================================================
    // entering main runs now
    //=======================================================================================
    print_message((string)(" Entering ")+CosmoThermVersion);

    //=======================================================================================
    // reading input data. For any empty entry, default values will be set
    // [see ./CosmoTherm_Plugins/initial_setup.cpp --> read_startup_data_parser()]
    //=======================================================================================

    read_startup_data_parser(filename, parameters, cosmos);

    // runmode chosen in terminal overwrites the one set in .ini file
    if(narg==3) parameters.runmode=args[narg-2];
    if(parameters.verbosity>=0)
        print_message("The chosen run mode is '" + parameters.runmode +"'");

    //=======================================================================================
    // general local variables
    //=======================================================================================
    double zstart=parameters.SPDE_pars.zs, zend=parameters.SPDE_pars.ze;

    //=======================================================================================
    // selected outputs
    //=======================================================================================
    //output_tau_ff_Fig(parameters.path+"tau_ff"+parameters.addname, 0.1, 2.0e+5, cosmos);
    //output_Regimes_Fig(parameters.path+"Regimes"+parameters.addname, 0.0009, 2.0e+5, cosmos);
    //output_Regimes_Fig_z(parameters.path+"Regimes_x"+parameters.addname, 1.0e-8, 1.0e+10, cosmos);
    //output_Regimes_Fig_cool(parameters.path+"Regimes_cool"+parameters.addname, 0.0009, 2.0e+6, cosmos);

    //=======================================================================================
    //
    // all default modes for heating and photon injection rate problems. This is
    // where all single thermalization scenarios are handled.
    //
    //=======================================================================================
    if(parameters.runmode=="default")

        run_CosmoTherm_default(parameters, cosmos);

    //=======================================================================================
    //
    // large energy release with loop over fX but fixed zX
    //
    //=======================================================================================
    else if(parameters.runmode=="visibility")
    {
        compute_visibility(parameters, cosmos);
    }

    // to setup multiple runs using submission script
    else if(parameters.runmode=="visibility-batch")
    {
        file_content pfc;
        parser_read_file(filename, pfc, 0);

        int nr=64;
        vector<double> eps_rho_arr(nr);
        init_xarr(1.0e-4, 0.9, &eps_rho_arr[0], nr, 1, 0);

        string path="./runfiles-vis/";
        create_directory_if_it_does_not_exist(path, 1);
        string filejob=path+"job.batch";
        ofstream call_file(filejob.c_str());
        call_file << "echo '\n executing file" + path + "job.batch \n'" << endl;
        call_file << "cd .." << endl;
        call_file << "export OMP_NUM_THREADS=1" << endl;

        for(int r=0; r<nr; r++)
        {
            std::ostringstream str;
            str.clear();
            string npfile=path+"parameters."+int_to_string(r, 3)+".dat";
            ofstream pfile(npfile.c_str());

            pfile << "runmode = visibility " << endl;

            for(int l=1; l<(int)pfc.lines.size(); l++)
                pfile << pfc.lines[l] << endl;

            str << endl << "visibility: Drho/rho = " << eps_rho_arr[r] << endl;
            str << "addition to filename at end = .Dlnrho_" << int_to_string(r, 3) << ".dat" << endl;

            pfile << str.str();
            pfile.close();

            call_file << "echo ' ./CosmoTherm " + npfile << " > " +npfile+"-log &'" << endl;
            call_file << "./CosmoTherm " + npfile << " > " +npfile+"-log &" << endl;
        }

        call_file.close();

        // make runfile executable
        change_to_executable(filejob);

        // make runfile executable
        system(("cd "+path+"; ./job.batch").c_str());
    }

    //=======================================================================================
    //
    // do delta-function energy injections [added 06.04.2013 and modified 22.03.2021]
    //
    //=======================================================================================
    else if(parameters.runmode=="Greens")

        compute_Greens_function_z(parameters, cosmos);

    //=======================================================================================
    //
    // do delta-function injection in nu and z Greens function [added 19.12.2013]
    //
    //=======================================================================================
    else if(parameters.runmode=="Greens-nu")

        compute_Greens_function_nu(parameters, cosmos);

    //=======================================================================================
    else if(parameters.runmode=="Greens-nu-z")

        compute_Greens_function_nu_z(parameters, cosmos);

    //=======================================================================================
    //=======================================================================================

//    //===================================================================================
//    //
//    // acousting heating cases using CKS 2012 with simplified heating treatement
//    //
//    //===================================================================================
//    else if(heating_mode==6)
//    {
//        throw_error("run_CosmoTherm_default", "mode not working right now", 2);
//
//        int lmax=10;
//        double A0=SPDE_pars.def_PDE_vars.A0;
//        double nS=SPDE_pars.def_PDE_vars.nS;
//        double n_run=SPDE_pars.def_PDE_vars.nrun;
//        Anisotropies Aniso(nS, n_run, cosm);
//
//        Aniso.set_perturbation_mode(pars.pertmode);
//        //Aniso.compute_mu_y_estimates(5.0e+4, 0.7, 1.3, 2.4e-9);
//
//        //===========================================================================
//        // first compute the anistropies and heating rates
//        //===========================================================================
//        string path_f=THERMALIZEPATH, ending;
//        vector<string> fnames;
//        fnames=Aniso.solve_anisotropy_fast(path_f+"./temp/Source", 1.0e+14, 20.0,
//                                           1.0e-4, 1.0e+0, ending, 200, lmax, lmax);
//
//        //===========================================================================
//        // estimates for final mu, y and Drho/rho
//        //===========================================================================
//        double mu, y, Drho_rho;
//        Aniso.compute_mu_y_rho(5.0e+4, A0, mu, y, Drho_rho);
//
//        write_info(pars, cosm, mu, y, Drho_rho, nS, n_run);
//
//        //===========================================================================
//        // CosmoTherm call
//        //===========================================================================
//        Solve_Thermalization_Problem_CKS(SPDE_pars, cosm, fnames[0]);
//    }

    //=======================================================================================
    //
    // runmodes that include the anisotropy modules. These are usually related to
    // computing the acoustic heating rates accurately
    //
    //=======================================================================================
    else if(parameters.runmode=="Aniso_sing")
    {
        print_message(" Starting perturbation computation");

        parameters.path+="Aniso.";

        // Even spacing in logz space
        vector<double> zvec(parameters.zpts);
        init_xarr(zstart, zend, &zvec[0], parameters.zpts, 1);

        Integral_data_k IDk;
        IDk.kvals.push_back(parameters.kmin/const_Mpc);
        Aniso_sing_controller output_controller(zvec, cosmos);

        // Create Anisotropies object (contains solver methods)
        double A0=parameters.SPDE_pars.def_PDE_vars.A0;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;
        double k0=parameters.SPDE_pars.def_PDE_vars.k0;

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity_anisotropy(parameters.verbosity);
        Aniso.kv = IDk.kvals[0];

        vector<Aniso_solution_data> solution_data;
        Aniso.solve_anisotropy_TKite(output_controller.get_zvec(),
                                    IDk.kvals[0]*const_Mpc,
                                    solution_data,
                                    parameters.lmax, parameters.lmax,
                                    false);

        // Add data to output controller
        output_controller.add_run(solution_data, 0);
        output_controller.create_output_file(parameters.path + "k." + parameters.addname);
        output_controller.analytic_approx_comp(parameters.path + "analytic_k_" + parameters.addname);
    }

    else if(parameters.runmode=="Aniso_heating")
    {
        print_message(" Starting perturbation computation");

        parameters.path+="Aniso.";

        Integral_data_k IDk;
        IDk.pmax=(int)(log(1.0*parameters.kpts)/log(2.0)+1);
        IDk.lgkmin=log(parameters.kmin/const_Mpc);
        IDk.lgkmax=log(parameters.kmax/const_Mpc);

        // Let Chebyshev choose k spacing
        double res=0.0;
        Integrate_using_Chebyshev(IDk.lgkmin, IDk.lgkmax, -IDk.pmax, 1.0, 1.0,
                                    func_kval,
                                    &IDk, &IDk.neval, &res);

        // Even spacing in logz space
        vector<double> zvec(parameters.zpts);
        init_xarr(zstart, zend, &zvec[0], parameters.zpts, 1);

        // Create output controller object (Contains data and all output methods)
        Aniso_heating_controller output_controller(zvec, IDk, cosmos);
        //Aniso_Snew_controller output_controller(zvec, IDk, cosmos);
        output_controller.set_power_spectrum(parameters.SPDE_pars.def_PDE_vars.nS,
                                             parameters.SPDE_pars.def_PDE_vars.nrun,
                                             parameters.SPDE_pars.def_PDE_vars.k0,
                                             parameters.SPDE_pars.def_PDE_vars.A0);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(IDk, output_controller, cout, parameters, cosmos)
#endif
        for (int i=0; i<(int)IDk.kvals.size(); i++)
        {

            // Create Anisotropies object (contains solver methods)
            double A0=parameters.SPDE_pars.def_PDE_vars.A0;
            double nS=parameters.SPDE_pars.def_PDE_vars.nS;
            double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;
            double k0=parameters.SPDE_pars.def_PDE_vars.k0;
            Anisotropies Aniso;
#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
            {
                Aniso=Anisotropies(cosmos);
            }
            Aniso.set_power_spectrum(nS, n_run, k0, A0);
            Aniso.set_perturbation_mode(parameters.pertmode);
            Aniso.set_verbosity_anisotropy(parameters.verbosity);
            Aniso.kv=IDk.kvals[i];

            // Create output vector
            vector<Aniso_solution_data> solution_data;
            // Run simulation
            Aniso.solve_anisotropy_TKite(output_controller.get_zvec(),
                                         IDk.kvals[i]*const_Mpc,
                                         solution_data,
                                         parameters.lmax, parameters.lmax,
                                         false);

            // Add data to output controller
            output_controller.add_run(solution_data, i);

            // Print out status update
            // (will be slightly out of order, but gives an idea of time)
            cout << " " << i+1 << "/" << (int)IDk.kvals.size() << "~"
                 << 100*(i+1)/(int)IDk.kvals.size() << "%" << endl;
        }

        output_controller.perform_k_integration();
        //output_controller.fill_with_TC(parameters.TC_cutoff);
        //output_controller.integrated_outputs(parameters.path + "int." + parameters.addname);
        output_controller.output_z_integrated_vals(parameters.path + "window." + parameters.addname);
        cout << output_controller.total_y()
             << " " << output_controller.total_mu()
             << endl;
        //output_controller.dQ_dz_table(parameters.path + "dQdz." + parameters.addname);
    }

    else if(parameters.runmode=="Snew_approx")
    {
        print_message(" Starting perturbation computation");

        parameters.path+="Aniso.";

        Integral_data_k IDk;
        IDk.pmax=(int)(log(1.0*parameters.kpts)/log(2.0)+1);
        IDk.lgkmin=log(parameters.kmin/const_Mpc);
        IDk.lgkmax=log(parameters.kmax/const_Mpc);

        // Let Chebyshev choose k spacing
        double res=0.0;
        Integrate_using_Chebyshev(IDk.lgkmin, IDk.lgkmax, -IDk.pmax, 1.0, 1.0,
                                    func_kval,
                                    &IDk, &IDk.neval, &res);

        // Even spacing in logz space
        vector<double> zvec(parameters.zpts);
        init_xarr(zstart, zend, &zvec[0], parameters.zpts, 1);

        // Create output controller object (Contains data and all output methods)
        //Aniso_heating_controller output_controller(zvec, IDk, cosmos);
        Aniso_Snew_controller output_controller(zvec, IDk, cosmos);
        output_controller.set_power_spectrum(parameters.SPDE_pars.def_PDE_vars.nS,
                                             parameters.SPDE_pars.def_PDE_vars.nrun,
                                             parameters.SPDE_pars.def_PDE_vars.k0,
                                             parameters.SPDE_pars.def_PDE_vars.A0);

         // Create Anisotropies object (contains solver methods)
         double A0=parameters.SPDE_pars.def_PDE_vars.A0;
         double nS=parameters.SPDE_pars.def_PDE_vars.nS;
         double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;
         double k0=parameters.SPDE_pars.def_PDE_vars.k0;
         Anisotropies Aniso = Anisotropies(cosmos);
         Aniso.set_power_spectrum(nS, n_run, k0, A0);
         Aniso.set_perturbation_mode(parameters.pertmode);
         Aniso.set_verbosity_anisotropy(parameters.verbosity);
         Aniso.kv=1.0;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(Aniso, IDk, output_controller, cout, parameters, cosmos)
#endif
        for (int i=0; i<(int)IDk.kvals.size(); i++)
        {
            // Create output vector
            vector<double> solution_data;
            // Run simulation
            for (int j=0; j<(int)output_controller.get_zvec().size(); j++)
            {
                solution_data.push_back( Aniso.Snew_approx(output_controller.get_zvec()[j], IDk.kvals[i]) );
            }

            // Add data to output controller
            output_controller.add_run(solution_data, i);

            // Print out status update
            // (will be slightly out of order, but gives an idea of time)
            cout << " " << i+1 << "/" << (int)IDk.kvals.size() << "~"
                 << 100*(i+1)/(int)IDk.kvals.size() << "%" << endl;
        }

        output_controller.perform_k_integration();
        //output_controller.fill_with_TC(parameters.TC_cutoff);
        output_controller.integrated_outputs(parameters.path + "int." + parameters.addname);
        cout << output_controller.total_y()
             << " " << output_controller.total_mu()
             << endl;
        //output_controller.dQ_dz_table(parameters.path + "dQdz." + parameters.addname);
    }

    else if(parameters.runmode=="Heat_approx")
    {
        print_message(" Starting approximate computation");

        parameters.path+="Aniso.";

        Integral_data_k IDk;
        IDk.pmax=(int)(log(1.0*parameters.kpts)/log(2.0)+1);
        IDk.lgkmin=log(parameters.kmin/const_Mpc);
        IDk.lgkmax=log(parameters.kmax/const_Mpc);

        // Even spacing in logz space
        vector<double> zvec(parameters.zpts);
        init_xarr(zstart, zend, &zvec[0], parameters.zpts, 1);

        Aniso_heating_controller output_controller(zvec, IDk, cosmos);
        //Aniso_Snew_controller output_controller(zvec, IDk, cosmos);
        output_controller.set_power_spectrum(parameters.SPDE_pars.def_PDE_vars.nS,
                                             parameters.SPDE_pars.def_PDE_vars.nrun,
                                             parameters.SPDE_pars.def_PDE_vars.k0,
                                             parameters.SPDE_pars.def_PDE_vars.A0);

        output_controller.fill_with_TC(0);
        output_controller.integrated_outputs(parameters.path + "int." + parameters.addname);
        cout << output_controller.total_y()
             << " " << output_controller.total_mu()
             << endl;
        //output_controller.dQ_dz_table(parameters.path + "dQdz." + parameters.addname);
    }
    //=======================================================================================
    else if(parameters.runmode=="GW_transfer")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.today = false;
        args.precision_damping = true;

        GW_sing_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_today")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.precision_damping = false;

        //GW_today_macro(args);
        GW_today_env_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_grid")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.today = true;
        args.precision_damping = false;

        GW_grid_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_gstar")
    {
        GW_macro_args args(parameters, &cosmos);
        args.precision_damping = true;

        GW_gstar_macro(args);
    }

    else if(parameters.runmode=="GW_transfer_damping")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = true;
        args.precision_damping = true;

        GW_damping_width_macro(args);
    }

    else if(parameters.runmode=="GW_fnu0")
    {
        GW_macro_args args(parameters, &cosmos);
        args.gstar = false;
        args.today = false;
        args.precision_damping = true;

        GW_fnu0_macro(args);
    }

    /*
    //=======================================================================================
    else if(parameters.runmode=="Aniso_sing_old")
    {
        if(parameters.verbosity>=0) print_message(" Starting perturbation computation");

        parameters.path+="Aniso";
        int lmax_g=parameters.lmax, lmax_Nu=2*lmax_g;
        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;

        cout << lmax_g << " " << nS << " " << n_run << " k= " << parameters.kmin << " Mpc^-1" << endl;
        cout << parameters.path << endl;
        // [TKITE] Removed wait for ease of running
        //wait_f_r();

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity_anisotropy(parameters.verbosity);

        vector<double> k_vector;
        k_vector.push_back(parameters.kmin);

        Aniso.solve_anisotropy(parameters.path, zstart, zend,
                                          k_vector,
                                          1, lmax_g, lmax_Nu,
                                          false); // [TODO] implement sing+fast
    }

    else if(parameters.runmode=="Aniso_old")
    {
        print_message(" Starting perturbation computation");
        if (parameters.kpts == 1)
        {
          cout << "Can't run this mode for only 1 k point. Did you mean to run Aniso_fast?" << endl;
          exit(0);
        }

        parameters.path+="Aniso";
        int lmax=parameters.lmax;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;


        cout << " lmax= " << lmax << " nS= " << nS << " nrun= " << n_run << endl << endl;
        cout << " pert_mode = " << parameters.pertmode << endl << endl;

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity_anisotropy(parameters.verbosity);

        vector<double> k_vector;
        k_vector.push_back(parameters.kmin);
        k_vector.push_back(parameters.kmax);

        if(parameters.runmode=="Aniso")
            Aniso.solve_anisotropy(parameters.path,
                                   zstart, zend,
                                   parameters.kmin, parameters.kmax,
                                   parameters.kpts, lmax, lmax);
        else
            Aniso.solve_anisotropy_fast(parameters.path,
                                        zstart, zend,
                                        parameters.kmin, parameters.kmax, ending,
                                        parameters.kpts, lmax, lmax);
    }

    //=======================================================================================
    else if(parameters.runmode=="Aniso_ampl_old")
    {
        if(parameters.verbosity>=0)
            print_message(" Starting perturbation computation for mode amplitude");

        parameters.path+=parameters.addname;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;
        double kref=10.0;

        int nNnu=20;
        double Rnu_min=0.2, Rnu_max=0.6;
        vector<double> Rnu(nNnu);
        init_xarr(Rnu_min, Rnu_max, &Rnu[0], nNnu, 1, 0);

        cout << " k = " << kref << endl;

        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;

        Anisotropies AA(cosmos);
        AA.set_power_spectrum(nS, n_run, k0, A0);
        AA.set_perturbation_mode(parameters.pertmode);
        AA.set_verbosity_anisotropy(parameters.verbosity);

        string path=parameters.path;
        ofstream resfile((parameters.path+".fit_Amplitudes"+AA.define_name(".dat")).c_str());
        resfile.precision(8);

        vector<double> avals;
        vector<double> sol;
        vector<double> cosf;
        vector<double> sinef;

        for(int k=0; k<nNnu; k++)
        {
            parameters.cosm_pars.Nnu=cosmos.Nnu_func(Rnu[k]);
            parameters.cosm_pars.Rec.f_ann=0;
            parameters.cosm_pars.Rec.include_CF=0;
            set_cosmology(parameters.cosm_pars, cosmos);

            Anisotropies Aniso(cosmos);
            Aniso.set_power_spectrum(nS, n_run, k0, A0);
            Aniso.set_perturbation_mode(parameters.pertmode);
            Aniso.set_verbosity_anisotropy(parameters.verbosity);

            parameters.path=path+"."+int_to_string(k, 3);

            vector<double> k_vector;
            k_vector.push_back(kref);

            Aniso.solve_anisotropy(parameters.path, zstart, zend, k_vector, 1, 12, 25, false);

            //========================================================================================
            // load solution
            //========================================================================================
            string fname=parameters.path+".gamma"+Aniso.define_name(".dat");
            ifstream ifile(fname.c_str());
            double dum;
            double aval, amin=5.0e-6, amax=5.0e-5;
            int cols=19;

            avals.clear();
            sol.clear();
            cosf.clear();
            sinef.clear();

            while(ifile)
            {
                ifile >> aval;

                if(!ifile) break;

                for(int l=1; l<cols-3; l++) ifile >> dum;

                if(aval<=amax && aval>=amin)
                {
                    avals.push_back(aval);
                    ifile >> dum;
                    sol.push_back(dum);
                    ifile >> dum;
                    cosf.push_back(dum);
                    ifile >> dum;
                    sinef.push_back(dum);
                }
                else for(int l=0; l<3; l++) ifile >> dum;
            }

            double Ac, As;
            find_best_fit(sol, cosf, sinef, Ac, As);

            cout << sol.size() << endl;
            cout << Ac << " " << As << endl;

            ofstream ofile((parameters.path+".fit"+int_to_string(k, 3)+Aniso.define_name(".dat")).c_str());
            ofile.precision(8);

            for(int l=0; l<(int)avals.size(); l++)
                ofile << avals[l] << " " << sol[l] << " " << Ac*cosf[l]+As*sinef[l] << endl;

            ofile.close();

            resfile << Rnu[k] << " " << cosmos.Nnu_func(Rnu[k]) << " " << Ac << " " << As << " "
                    << sqrt(Ac*Ac+As*As) << " " << cosmos.k_eq()/(kref/const_Mpc) << endl;
        }

    }

    //=======================================================================================
    else if(parameters.runmode=="Aniso_regs_old")
    {
        if(parameters.verbosity>=0)
            print_message(" Starting perturbation computation for different k-ranges");

        parameters.path+=parameters.addname;
        int lmax=parameters.lmax;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;

        cout << " lmax= " << lmax << " nS= " << nS << " nrun= " << n_run << endl;
        cout << " pert_mode = " << parameters.pertmode << endl << endl;

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity_anisotropy(parameters.verbosity);

        double kmin=1.0e-4;
        int nkp=14, nreg=9;
        if(parameters.pertmode==3 || parameters.pertmode==4) nkp=14;

        for(int r=0; r<nreg; r++)
        {
            vector<double> k_vector;
            k_vector.push_back(kmin);
            k_vector.push_back(kmin*10.);

            Aniso.solve_anisotropy(parameters.path+".reg"+int_to_string(r),
                                   zstart, zend, k_vector,
                                   nkp, lmax, lmax, true);

            kmin*=10;
            nkp*=2;
        }

        //========================================================================
        // combine all heating rates to one file
        //========================================================================
        if(parameters.verbosity>=0) print_message(" Reading heating rates ");
        vector<double> nvals;
        vector<vector<double> > reg_vals;
        vector<vector<vector<double> > > all_rates(nreg);
        string nm;
        char strdum[256];

        int ncol;
        double dum;

        for(int r=0; r<nreg; r++)
        {
            nm=parameters.path+".reg"+int_to_string(r)+".heating.var_nS"+ending;
            ifstream ifile(nm.c_str());

            ifile.getline(strdum, 256);
            ifile >> nm;
            ifile >> ncol;

            // read values of nS
            ifile >> nm;
            nvals.resize(ncol-2);
            for(int l=2; l<ncol; l++) ifile >> nvals[l-2];

            vector<double> vals(ncol);
            reg_vals.clear();

            while(ifile)
            {
                for(int l=0; l<ncol && ifile; l++) ifile >> vals[l];

                if(ifile) reg_vals.push_back(vals);
            }

            all_rates[r]=reg_vals;

            ifile.close();
        }

        //========================================================================
        // output all rates
        //========================================================================
        if(parameters.verbosity>=0) print_message(" Writing heating rates ");
        nm=parameters.path+".all_regs.heating.var_nS"+ending;
        ofstream ofile(nm.c_str());
        ofile.precision(16);

        vector<double> Int_y(ncol, 0.0), Int_y_kg1(ncol, 0.0), Int_mu(ncol, 0.0);

        for(int k=1; k<(int)all_rates[0].size(); k++)
        {
            ofile << scientific << all_rates[0][k][0] << " "  << all_rates[0][k][1] << " ";

           for(int c=2; c<ncol; c++)
            {
                dum=0.0;
                double Dlna=log(all_rates[0][k][0]/all_rates[0][k-1][0]);

                for(int r=4; r<nreg; r++) dum+=all_rates[r][k][c];

                // only part from k>=1 Mpc^-1
                if(1.0/all_rates[0][k][0]<=5e+4)
                    Int_y_kg1[c]+=dum*Dlna;

                for(int r=0; r<(int)min(4, nreg); r++) dum+=all_rates[r][k][c];

                // all part
                if(1.0/all_rates[0][k][0]<=5e+4)
                    Int_y[c] +=dum*Dlna;
                else
                    Int_mu[c]+=dum*Dlna*exp(-pow(1.0/all_rates[0][k][0]/1.98e+6, 2.5));

                ofile << scientific << dum << " ";
            }

            ofile << endl;
        }

        ofile.close();

        //========================================================================
        // output y and mu - tntegrals
        //========================================================================
        if(parameters.verbosity>=0) print_message(" Writing y/mu-Ints ");
        nm=parameters.path+".y_mu_Ints"+ending;
        ofile.open(nm.c_str());
        ofile.precision(16);

        for(int c=2; c<ncol; c+=3)
            ofile << scientific << nvals[c-2] << " " << 0.25*Int_y_kg1[c] << " "
                  << 0.25*Int_y[c] << " " << 1.4*Int_mu[c] << endl;

        ofile.close();
    }

    //=======================================================================================
    else if(parameters.runmode=="Approx_old")
    {
        if(parameters.verbosity>=0)
            print_message(" Starting computation for heating approximations");
        parameters.path+="dQdz"+parameters.addname;
        double nS=parameters.SPDE_pars.def_PDE_vars.nS;
        double n_run=parameters.SPDE_pars.def_PDE_vars.nrun;

        cout << parameters.path << endl;
        wait_f_r();

        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;
        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity_anisotropy(parameters.verbosity);

        Aniso.compute_approximations(parameters.path, zstart, zend);
    }
    */
    //=======================================================================================
    else
    {
        stringstream err_mess;
        err_mess << "the chosen runmode \"" << parameters.runmode
                 << "\" does not exist or contains a typo ";
        print_error(err_mess.str());
    }

    //=======================================================================================
    // cleaning up
    //=======================================================================================
    free_all_splines_JC();

    if(parameters.verbosity>=0) print_message((string)(" Exiting ")+CosmoThermVersion);

    return 0;
}
//==================================================================================================
//==================================================================================================
