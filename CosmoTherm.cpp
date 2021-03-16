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
#include <omp.h>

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

#define CosmoThermVersion "CosmoTherm v1.2b"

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
#include "./CosmoTherm_Plugins/global_variables.cpp"
#include "./CosmoTherm_Plugins/global_functions.cpp"
#include "./CosmoTherm_Plugins/initial_setup.cpp"
#include "./CosmoTherm_Plugins/functions_Aniso_runmodes.cpp"

//==================================================================================================
//
// main call of CosmoTherm. Here parameters and runmodes are handled.
//
//==================================================================================================
int main(int narg, char *args[])
{
    //=======================================================================================
    // preparing all arguments
    //=======================================================================================
    string filename=args[narg-1], ending;

    int nzp=30, nzis=0, nzie=nzp;
    string label="";

    if(narg==2){}
    else if(narg==3)
    {
        string solvermode=args[narg-2];
    }
    else if(narg==5)
    {
		label=args[narg-2];
		string dumstr=args[narg-3];
		nzie=(int)atof(dumstr.c_str());
		dumstr=args[narg-4];
		nzis=(int)atof(dumstr.c_str());
    }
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
    print_message("The chosen run mode is '" + parameters.runmode +"'");

    //=======================================================================================
    // general local variables
    //=======================================================================================
    const inputs_Solve_PDE SPDE_pars=parameters.SPDE_pars;
    int heating_mode=SPDE_pars.def_PDE_vars.heating_mode;
    double zstart=SPDE_pars.zs, zend=SPDE_pars.ze;

    //=======================================================================================
    //
    // all default modes for heating and photon injection rate problems.
    //
    //=======================================================================================
    if(parameters.runmode=="default")
    {
        print_message(" Starting thermalization computation");

        Set_verbosity_PDE_Solver(parameters.verbosity-1);

        if(heating_mode<=5 || heating_mode>=9)
        {
            No_careful_initial_part();  // Do not run extra finely at the beginning
            //Do_careful_initial_part();  // Do extra finely at the beginning
            No_temperature_shift();

            // do delta-function injection in nu and z for specified case [added 19.12.2013]
            if(heating_mode==9)
            {
                Do_careful_initial_part();
                parameters.SPDE_pars.ze=200.0;
            }

            Solve_Thermalization_Problem(parameters.SPDE_pars, cosmos);
        }

        //===================================================================================
        //
        // acousting heating cases using CKS 2012 with simplified heating treatement
        //
        //===================================================================================
        else if(heating_mode==6)
        {
            int lmax=10;
            double A0=SPDE_pars.def_PDE_vars.A0;
            double nS=SPDE_pars.def_PDE_vars.nS;
            double n_run=SPDE_pars.def_PDE_vars.nrun;
            double k0=SPDE_pars.def_PDE_vars.k0;
            Anisotropies Aniso(cosmos);
            Aniso.set_power_spectrum(nS, n_run, k0, A0);

            Aniso.set_perturbation_mode(parameters.pertmode);

            //Aniso.compute_mu_y_estimates(5.0e+4, 0.7, 1.3, 2.4e-9);
            //exit(0);

            //===========================================================================
            // first compute the anistropies and heating rates
            //===========================================================================
            string path_f=THERMALIZEPATH;

            vector<double> k_vector;
            k_vector.push_back(1.0e-4);
            k_vector.push_back(1.0e+0);

            Aniso.solve_anisotropy(path_f+"./temp/Source", 1.0e+14, 20.0,
                                          k_vector, 200, lmax, lmax, true);

            ending=Aniso.define_name(".fast.dat");

            vector<string> fnames;
            fnames.push_back(path_f+".sources.z"+ending);
            fnames.push_back(path_f+".heating.var_nS"+ending);

            //===========================================================================
            // estimates for final mu, y and Drho/rho
            //===========================================================================
            double mu, y, Drho_rho;

            Aniso.compute_mu_y_rho(5.0e+4, A0, mu, y, Drho_rho);

            write_info(parameters, cosmos, mu, y, Drho_rho, nS, n_run);

            //===========================================================================
            // thermalization calculation
            //===========================================================================
            Solve_Thermalization_Problem_CKS(SPDE_pars, cosmos, fnames[0]);
        }

        //===================================================================================
        //
        // initialize with mu set to const and compute visibility function
        //
        //===================================================================================
        else if(heating_mode==7)
        {
            parameters.SPDE_pars.def_PDE_vars.heating_mode=6;

            int nzp=30;
            vector<double> zsarr(nzp);
            vector<double> Jarr(nzp);
            init_xarr(5.0e+4, 1.0e+7, &zsarr[0], nzp, 1, 0);

            for(int k=nzis; k<nzie; k++)
            {
                parameters.SPDE_pars.ze=2.0e+4;
                parameters.SPDE_pars.ze=zsarr[k]*0.98;
                parameters.SPDE_pars.zs=zsarr[k];
                parameters.SPDE_pars.addname=".k_"+int_to_string(k, 2)+parameters.addname;

                vector<double> results;
                Solve_Thermalization_Problem(parameters.SPDE_pars, cosmos, results);

                cout << parameters.SPDE_pars.ze << " " << results[0] << endl;

                Jarr[k]=results[0];
            }

            //===============================================================================
            // output spectral distortion visibility function
            //===============================================================================
            string name=parameters.path+"J_func."+label+parameters.addname;
            ofstream ofile(name.c_str());
            ofile.precision(10);

            for(int k=nzis; k<nzie; k++) ofile << zsarr[k] << " " << Jarr[k] << endl;

            ofile.close();
        }

        //===================================================================================
        //
        // do delta-function energy injections [added 06.04.2013]
        //
        //===================================================================================
        else if(heating_mode==8)
        {
            parameters.SPDE_pars.def_PDE_vars.heating_mode=7;

            int nzp=40;
            vector<double> zsarr(nzp);
            init_xarr(zend, zstart, &zsarr[0], nzp, 1, 0);

            for(int k=nzis; k<nzie; k++)
            {
                parameters.SPDE_pars.ze=200.0;
                parameters.SPDE_pars.zs=zsarr[k]*1.02; // start heating a bit before injection redshift
                parameters.SPDE_pars.def_PDE_vars.z_h=zsarr[k];     // heating redshift

                parameters.SPDE_pars.addname=".k_"+int_to_string(k, 3)+parameters.addname;

                Solve_Thermalization_Problem(parameters.SPDE_pars, cosmos);
            }
        }
    }

    //=======================================================================================
    //
    // do delta-function injection in nu and z Greens function [added 19.12.2013]
    //
    //=======================================================================================
    else if(parameters.runmode=="Greens_nu")
    {
        parameters.SPDE_pars.def_PDE_vars.heating_mode=9;
        parameters.SPDE_pars.ze=200.0;
        parameters.SPDE_pars.def_PDE_vars.DN_N_inj=-1.0e-8;

        string addnm=parameters.addname;

        //int nx0=10;
        //double x0arr[10]={0.001, 0.005, 0.01, 0.05, 0.1, 0.5, 1.0, 3.6, 5.0, 10.0};
        //string x0starr[10]={".x0_0.001", ".x0_0.005", ".x0_0.01", ".x0_0.05", ".x0_0.1",
        //                    ".x0_0.5", ".x0_1.0", ".x0_3.6", ".x0_5.0", ".x0_10.0"};

        int nx0=30;
        double x0arr[30];
        init_xarr(1.0e-3, 15.0, &x0arr[0], nx0, 1, 0);
        //init_xarr(1.0e-4, 1.0e-2, &x0arr[0], nx0, 1, 0);
        //init_xarr(1.0e-3, 15.0, &x0arr[0], nx0, 1, 0);
        //init_xarr(3.5, 3.9, &x0arr[0], nx0, 1, 0);
        //init_xarr(0.03, 0.04, &x0arr[0], nx0, 1, 0);

        ofstream ofile((parameters.path+"Jfunc_x0"+addnm).c_str());
        ofile.precision(16);

        // save initial values for x-range
        double xmin=parameters.SPDE_pars.xmin, xmax=parameters.SPDE_pars.xmax;

        for(int k=nx0-1; k>=0; k--)
        {
            vector<double> results;
            //string addnmk=x0starr[k]+addnm;
            parameters.SPDE_pars.addname=int_to_string(k)+addnm;
            double xlow=xmin, xup=xmax;

            /*if(zstart<=5.0e+4)
             {
             double yest=4.84e-11*pow(zstart, 2);
             double fac=2.0*sqrt(log(2.0)*yest);
             xlow=max(parameters.xmin, x0arr[k]*exp(-10.0*fac));
             xup=min(parameters.xmax, x0arr[k]*exp(10.0*fac));
             }
             */

            // to allow varying frequency range
            parameters.SPDE_pars.xmin=xlow;
            parameters.SPDE_pars.xmax=xup;
            parameters.SPDE_pars.def_PDE_vars.xinj=x0arr[k];
            Solve_Thermalization_Problem(parameters.SPDE_pars, cosmos, results);

            ofile << scientific << x0arr[k] << " " << results[1] << " " << results[2]
                                            << " " << results[3] << " " << results[4]
                                            << " " << results[2]/results[1]
                                            << " " << 1.401*x0arr[k]*0.3702*results[3]
                                            << endl;
        }

        ofile.close();
    }

    //=======================================================================================
    else if(parameters.runmode=="Greens_nu_z")
    {
        parameters.SPDE_pars.def_PDE_vars.heating_mode=9;
        parameters.SPDE_pars.ze=200.0;
        parameters.SPDE_pars.def_PDE_vars.DN_N_inj=-1.0e-7;

        string addnm=parameters.addname;
        vector<double> results;

        int nx0=14;
        double zarr[14]={5.0e+3, 1.0e+4, 2.0e+4, 3.0e+4, 4.0e+4, 5.0e+4,
                         6.0e+4, 7.0e+4, 8.0e+4, 9.0e+4, 1.0e+5, 1.5e+5,
                         2.0e+5, 3.0e+5};

        string zstarr[14]={".zi_5.0e+3", ".zi_1.0e+4", ".zi_2.0e+4", ".zi_3.0e+4",
                           ".zi_4.0e+4", ".zi_5.0e+4", ".zi_6.0e+4", ".zi_7.0e+4",
                           ".zi_8.0e+4", ".zi_9.0e+4", ".zi_1.0e+5", ".zi_1.5e+5",
                           ".zi_2.0e+5", ".zi_3.0e+5"};

        ofstream ofile((parameters.path+"Jfunc_x0"+addnm).c_str());
        ofile.precision(16);

        for(int k=0; k<nx0; k++)
        {
            results.clear();
            parameters.SPDE_pars.addname=zstarr[k]+addnm;

            parameters.SPDE_pars.zs=zarr[k];
            Solve_Thermalization_Problem(parameters.SPDE_pars, cosmos, results);

            ofile << scientific << zarr[k] << " " << results[1] << " " << results[2]
                                           << " " << results[3] << " " << results[4]
                                           << " " << results[2]/results[1] << endl;
        }

        ofile.close();
    }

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
        IDk.kvals.push_back(parameters.k/const_Mpc);
        Aniso_sing_controller output_controller(zvec, cosmos);

        // Create Anisotropies object (contains solver methods)
        double A0=SPDE_pars.def_PDE_vars.A0;
        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;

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
        output_controller.set_power_spectrum(SPDE_pars.def_PDE_vars.nS,
                                             SPDE_pars.def_PDE_vars.nrun,
                                             SPDE_pars.def_PDE_vars.k0,
                                             SPDE_pars.def_PDE_vars.A0);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(IDk, output_controller, cout, parameters, cosmos, SPDE_pars)
#endif
        for (int i=0; i<(int)IDk.kvals.size(); i++)
        {

            // Create Anisotropies object (contains solver methods)
            double A0=SPDE_pars.def_PDE_vars.A0;
            double nS=SPDE_pars.def_PDE_vars.nS;
            double n_run=SPDE_pars.def_PDE_vars.nrun;
            double k0=SPDE_pars.def_PDE_vars.k0;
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
        output_controller.set_power_spectrum(SPDE_pars.def_PDE_vars.nS,
                                             SPDE_pars.def_PDE_vars.nrun,
                                             SPDE_pars.def_PDE_vars.k0,
                                             SPDE_pars.def_PDE_vars.A0);

         // Create Anisotropies object (contains solver methods)
         double A0=SPDE_pars.def_PDE_vars.A0;
         double nS=SPDE_pars.def_PDE_vars.nS;
         double n_run=SPDE_pars.def_PDE_vars.nrun;
         double k0=SPDE_pars.def_PDE_vars.k0;
         Anisotropies Aniso = Anisotropies(cosmos);
         Aniso.set_power_spectrum(nS, n_run, k0, A0);
         Aniso.set_perturbation_mode(parameters.pertmode);
         Aniso.set_verbosity_anisotropy(parameters.verbosity);
         Aniso.kv=1.0;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(Aniso, IDk, output_controller, cout, parameters, cosmos, SPDE_pars)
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
        output_controller.set_power_spectrum(SPDE_pars.def_PDE_vars.nS,
                                             SPDE_pars.def_PDE_vars.nrun,
                                             SPDE_pars.def_PDE_vars.k0,
                                             SPDE_pars.def_PDE_vars.A0);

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
        print_message(" Starting GW transfer computation");

        parameters.path+="GW.";

        GW_evol *GW_obj = new GW_evol(cosmos, parameters.zpts, parameters.k);
        GW_obj->verbosity = 2;
        GW_obj->solve_till_convergence();
        GW_obj->write_output(parameters.path + parameters.addname);
        GW_obj->write_run_json(parameters.path + parameters.addname);
        delete GW_obj;
    }

    else if(parameters.runmode=="GW_transfer_today")
    {
        print_message(" Starting GW transfer computation");

        parameters.path+="GW.";

        // Even spacing in logk space
        vector<double> kvec(parameters.kpts);
        init_xarr(parameters.kmin, parameters.kmax, &kvec[0], parameters.kpts, 1, 0);

        vector<double> h_vec(parameters.kpts);
        vector<double> hprime_vec(parameters.kpts);
        vector<double> h_env_vec(parameters.kpts);
        vector<double> hprime_env_vec(parameters.kpts);

        vector<double> h_damp_vec(parameters.kpts);
        vector<double> hprime_damp_vec(parameters.kpts);
        vector<double> h_damp_env_vec(parameters.kpts);
        vector<double> hprime_damp_env_vec(parameters.kpts);


#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), \
        schedule(dynamic,1), \
        shared(cout, parameters, cosmos, kvec, h_vec, hprime_vec, h_damp_vec, \
        hprime_damp_vec, h_env_vec, hprime_env_vec, h_damp_env_vec, hprime_damp_env_vec)
#endif
        for (int i=0; i<(int)kvec.size(); i++)
        {
            GW_evol *GW_obj;
#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
            {
                GW_obj = new GW_evol(cosmos, parameters.zpts, kvec[i], true);
            }
            cout << i+1 << "/" << kvec.size() << endl;
            GW_obj->solve_till_convergence();

            h_vec[i] = GW_obj->free_h_vals[parameters.zpts-1];
            hprime_vec[i] = GW_obj->free_hprime_vals[parameters.zpts-1];
            h_env_vec[i] = GW_obj->get_envelope_interp(GW_obj->free_h_vals, GW_obj->free_hprime_vals)[parameters.zpts-1];
            hprime_env_vec[i] = kvec[i]*h_env_vec[i];

            h_damp_vec[i] = GW_obj->h_vals[parameters.zpts-1];
            hprime_damp_vec[i] = GW_obj->hprime_vals[parameters.zpts-1];
            h_damp_env_vec[i] = GW_obj->get_envelope_interp(GW_obj->h_vals, GW_obj->hprime_vals)[parameters.zpts-1];
            hprime_damp_env_vec[i] = kvec[i]*h_damp_env_vec[i];

#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
            {
                delete GW_obj;
            }
        }

        ofstream ofile;
        string fname = parameters.path + parameters.addname + ".dat";
        ofile.open(fname.c_str());
        if(!ofile) throw_error("GW_evol::write_output", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << "# k\\,[\\rm\\,Mpc^{-1}]"
              << " h_{\\rm\\,free} h'_{\\rm\\,free}"
              << " h^{\\rm\\,envelope}_{\\rm\\,free} h'^{\\rm\\,envelope}_{\\rm\\,free}"
              << " h_{\\rm\\,damp} h'_{\\rm\\,damp}"
              << " h^{\\rm\\,envelope}_{\\rm\\,damp} h'^{\\rm\\,envelope}_{\\rm\\,damp}"
              << endl;
        for (int i=0; i<parameters.kpts; i++)
        {
            ofile << kvec[i]
                  << " " << h_vec[i]
                  << " " << hprime_vec[i]
                  << " " << h_env_vec[i]
                  << " " << hprime_env_vec[i]
                  << " " << h_damp_vec[i]
                  << " " << hprime_damp_vec[i]
                  << " " << h_damp_env_vec[i]
                  << " " << hprime_damp_env_vec[i]
                  << endl;
        }
        ofile.close();
        kvec.clear();
        h_vec.clear();
        hprime_vec.clear();
        h_damp_vec.clear();
        hprime_damp_vec.clear();
    }

    else if(parameters.runmode=="GW_transfer_grid")
    {
        print_message(" Starting GW transfer computation");

        parameters.path+="GW.";

        // Even spacing in logk space
        vector<double> kvec(parameters.kpts);
        init_xarr(parameters.kmin, parameters.kmax, &kvec[0], parameters.kpts, 1, 0);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(cout, parameters, cosmos, kvec)
#endif
        for (int i=0; i<(int)kvec.size(); i++)
        {
            GW_evol *GW_obj;
#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
            {
                GW_obj = new GW_evol(cosmos, parameters.zpts, kvec[i]);
            }
            cout << i+1 << "/" << kvec.size() << endl;
            GW_obj->solve_till_convergence();
            GW_obj->write_reduced_output(parameters.path + "k" + int_to_string(i) + "." + parameters.addname);
            GW_obj->write_run_json(parameters.path + "k" + int_to_string(i) + "." + parameters.addname);

#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
            {
                delete GW_obj;
            }
        }
        kvec.clear();
    }
    //=======================================================================================
    else if(parameters.runmode=="Aniso_sing_old")
    {
        print_message(" Starting perturbation computation");

        parameters.path+="Aniso";
        int lmax_g=parameters.lmax, lmax_Nu=2*lmax_g;
        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;

        cout << lmax_g << " " << nS << " " << n_run << " k= " << parameters.k << " Mpc^-1" << endl;
        cout << parameters.path << endl;
        // [TKITE] Removed wait for ease of running
        //wait_f_r();

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity_anisotropy(parameters.verbosity);

        vector<double> k_vector;
        k_vector.push_back(parameters.k);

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
        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;

        cout << " lmax= " << lmax << " nS= " << nS << " nrun= " << n_run << endl << endl;
        cout << " pert_mode = " << parameters.pertmode << endl << endl;

        Anisotropies Aniso(cosmos);
        Aniso.set_power_spectrum(nS, n_run, k0, A0);
        Aniso.set_perturbation_mode(parameters.pertmode);
        Aniso.set_verbosity_anisotropy(parameters.verbosity);

        vector<double> k_vector;
        k_vector.push_back(parameters.kmin);
        k_vector.push_back(parameters.kmax);

        Aniso.solve_anisotropy(parameters.path,
                               zstart, zend,
                               k_vector,
                               parameters.kpts,  lmax, lmax,
                               parameters.aniso_fast);
    }

    //=======================================================================================
    else if(parameters.runmode=="Aniso_ampl_old")
    {
        print_message(" Starting perturbation computation for mode amplitude");

        parameters.path+=parameters.addname;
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
        print_message(" Starting perturbation computation for different k-ranges");

        parameters.path+=parameters.addname;
        int lmax=parameters.lmax;
        double nS=SPDE_pars.def_PDE_vars.nS;
        double n_run=SPDE_pars.def_PDE_vars.nrun;
        double k0=SPDE_pars.def_PDE_vars.k0;
        double A0=SPDE_pars.def_PDE_vars.A0;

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
        print_message(" Reading heating rates ");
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
        print_message(" Writing heating rates ");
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
        print_message(" Writing y/mu-Ints ");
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
        print_message(" Starting computation for heating approximations");
        parameters.path+="dQdz"+parameters.addname;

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

    //=======================================================================================
    else
    {
        stringstream err_mess;
        err_mess << "the chosen runmode \"" << parameters.runmode << "\" does not exist or contains a typo ";
        print_error(err_mess.str());
    }

    free_all_splines_JC();

    print_message((string)(" Exiting ")+CosmoThermVersion);

    return 0;
}
//==================================================================================================
//==================================================================================================
