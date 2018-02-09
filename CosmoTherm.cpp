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
// 04/12/2017 updated cosmology object, Recfast++ and physical constants file
// 19/12/2013 added runmode for Greens function of frequency injection

//==================================================================================================
// Standards
//==================================================================================================
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <ctime>
#include <iomanip>
#include <cmath>
#include <limits.h>
#include <vector>

//==================================================================================================
// required libs
//==================================================================================================
#include "routines.h"
#include "parser.h"
#include "Cosmos.h"
#include "Anisotropies.h"

double const_HI_A2s_1s = const_HI_A2s_1s_0;                         // initial setting of the values
double const_sigT      = const_sigT_0;
double const_HeI_A2s_1s = const_HeI_A2s_1s_0;

#include "constants.Recfast.h"
double RECFAST_atomic_constants::RF_Lam2s1sH = 8.22458; // Recfast++ default value (old value)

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
// changes to these files one should type "make clean" before "make"
//==================================================================================================
#include "./Modules/global_variables.cpp"
#include "./Modules/global_functions.cpp"
#include "./Modules/initial_setup.cpp"

//==================================================================================================
void write_info(Parameters_form_initfile &p, Cosmos &cosmos, 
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
#include "gsl/gsl_multimin.h"

struct minimizer_Data
{
    vector<double> Sol, cosv, sinv;
};

double f_chisq(const gsl_vector *v, void *params)
{
    double A1=gsl_vector_get(v, 0);
    double A2=gsl_vector_get(v, 1);
    
    minimizer_Data *p = (minimizer_Data *)params;
    
    double residual=0.0;
    for(int k=0; k<(int)p->Sol.size(); k++)
        residual+=pow( p->Sol[k] - A1*p->cosv[k] - A2*p->sinv[k], 2);
    
    return residual;
}

//--------------------------------------------------------------------------------------------------
int find_best_fit(vector<double> &av, vector<double> &bv, vector<double> &cv, double &Ac, double &As)
{
    minimizer_Data MinData;
    
    MinData.Sol=av;
    MinData.cosv=bv;
    MinData.sinv=cv;
    
    const gsl_multimin_fminimizer_type *T = gsl_multimin_fminimizer_nmsimplex2;
    gsl_multimin_fminimizer *s = NULL;
    gsl_vector *ss, *x;
    gsl_multimin_function minex_func;
    
    size_t iter = 0;
    int status;
    double size;
    
    /* estimate total amplitude */
    double residual=0.0;
    for(int k=0; k<(int)MinData.Sol.size(); k++)
        residual+=pow(MinData.Sol[k], 2);
    
    residual=sqrt(residual/MinData.Sol.size());
    
    /* Starting point */
    x = gsl_vector_alloc (2);
    gsl_vector_set (x, 0, residual);
    gsl_vector_set (x, 1, residual);
    
    /* Set initial step sizes to 1 */
    ss = gsl_vector_alloc (2);
    gsl_vector_set (ss, 0, 0.002);
    gsl_vector_set (ss, 1, 0.002);
    
    /* Initialize method and iterate */
    minex_func.n = 2;
    minex_func.f = f_chisq;
    minex_func.params = (void *) &MinData;
    
    s = gsl_multimin_fminimizer_alloc (T, minex_func.n);
    gsl_multimin_fminimizer_set (s, &minex_func, x, ss);
    
    do
    {
        iter++;
        status = gsl_multimin_fminimizer_iterate(s);
        
        if(status) break;
        
        size = gsl_multimin_fminimizer_size (s);
        status = gsl_multimin_test_size (size, residual*1.0e-3);
        
        if (status == GSL_SUCCESS)
        {
            printf (" converged to minimum\n");
        }
    }
    while (status == GSL_CONTINUE && iter < 10000);
    
    Ac=gsl_vector_get (s->x, 0);
    As=gsl_vector_get (s->x, 1);
    
    gsl_vector_free(x);
    gsl_vector_free(ss);
    gsl_multimin_fminimizer_free (s);
    
    return status;
}

//==================================================================================================
//
// main call of CosmoTherm. Here parameters are handled.
//
//==================================================================================================
int main(int narg, char *args[])
{
    //===================================================================================
    // preparing all arguments
    //===================================================================================
    string filename=args[narg-1], mode="", ending;
    
    int nzp=30, nzis=0, nzie=nzp;
    string label="";

    if(narg==2){}
    else if(narg==3)
    {
        string solvermode=args[narg-2];
        mode=args[narg-2];
    }
    else if(narg==5)
    {
		label=args[narg-2];
		string dumstr=args[narg-3];
		nzie=(int)atof(dumstr.c_str());
		dumstr=args[narg-4];
		nzis=(int)atof(dumstr.c_str());
    }
    else{ cerr << " Too many/few parameters " << endl; exit(1); }
     
    print_message(" Entering CosmoTherm v1.0");
    
    //===================================================================================
    // reading input data. For any empty entry, default values will be set
    // [see ./Modules/initial_setup.cpp --> read_startup_data_parser()]
    //===================================================================================
    //read_startup_data(filename, parameters, cosmos);
    read_startup_data_parser(filename, parameters, cosmos);

    //===================================================================================
    //
    // all default modes for heating and photon injection rate problems.
    //
    //===================================================================================
    if(mode=="")
    {
        print_message(" Starting thermalization computation");
        
        if(parameters.Te_mode<=5 || parameters.Te_mode>9)
        {
            No_careful_initial_part();  // Do not run extra finely at the beginning
            No_temperature_shift();
            
            Solve_Thermalization_Problem(parameters.xmin, parameters.xmax, 
                                         parameters.zstart, parameters.zend,
                                         parameters.Te_mode, parameters.f_ann,
                                         parameters.z_h,
                                         parameters.npts, cosmos,
                                         parameters.path, parameters.addname);
        }
        
        //===================================================================================
        //
        // acousting heating cases using CKS 2012 with simplified heating treatement
        //
        //===================================================================================
        else if(parameters.Te_mode==6)
        {
            int lmax=10;
            double nS=parameters.f_ann;
            double n_run=parameters.z_h;
            Anisotropies Aniso(nS, n_run, cosmos);
            
            Aniso.set_perturbation_mode(parameters.pertmode);
            
            //Aniso.compute_mu_y_estimates(5.0e+4, 0.7, 1.3, 2.4e-9);
            //exit(0);
            
            //===========================================================================
            // first compute the anistropies and heating rates
            //===========================================================================
            string path_f=THERMALIZEPATH;
            Aniso.solve_anisotropy_fast(path_f+"./temp/Source", 1.0e+14, 20.0,
                                        1.0e-4, 1.0e+0, ending, 200, lmax, lmax);
            
            //===========================================================================
            // estimates for final mu, y and Drho/rho
            //===========================================================================
            double mu, y, Drho_rho;
            Aniso.compute_mu_y_rho(5.0e+4, 2.4e-9, mu, y, Drho_rho);
            
            write_info(parameters, cosmos, mu, y, Drho_rho, nS, n_run);
            
            //===========================================================================
            // thermalization calculation
            //===========================================================================
            Solve_Thermalization_Problem_CKS(parameters.xmin, parameters.xmax,
                                             parameters.zstart, parameters.zend,
                                             nS, n_run, 2.4e-9,
                                             path_f+"./temp/Source.sources.z.Dod.fast.dat",
                                             parameters.npts, cosmos,
                                             parameters.path, parameters.addname);
        }

        //===================================================================================
        //
        // initialize with mu set to const and compute visibility function
        //
        //===================================================================================
        else if(parameters.Te_mode==7)
        {
            parameters.Te_mode=6;

            int nzp=30;
            vector<double> zsarr(nzp);
            vector<double> Jarr(nzp);
            init_xarr(5.0e+4, 1.0e+7, &zsarr[0], nzp, 1, 0);
            
            for(int k=nzis; k<nzie; k++)
            {
                parameters.zend=2.0e+4;
                parameters.zend=zsarr[k]*0.98;
                parameters.zstart=zsarr[k];
                string addnm=".k_"+int_to_string(k, 2)+parameters.addname;
                vector<double> results;
                
				Solve_Thermalization_Problem(parameters.xmin, parameters.xmax,
                                             parameters.zstart, parameters.zend,
                                             parameters.Te_mode, parameters.f_ann,
                                             parameters.z_h,
                                             parameters.npts, cosmos,
                                             parameters.path, addnm, results);
                
                cout << parameters.zstart << " " << results[0] << endl;
                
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
        // do delta-function energy injections
        //
        // added 06.04.2013
        //===================================================================================
        else if(parameters.Te_mode==8)
        {
            parameters.Te_mode=7;
            
            int nzp=40;
            vector<double> zsarr(nzp);
            init_xarr(parameters.zend, parameters.zstart, &zsarr[0], nzp, 1, 0);
            
            for(int k=nzis; k<nzie; k++)
            {
                parameters.zend=200.0;
                parameters.zstart=zsarr[k]*1.02; // start heating a bit before injection redshift
                parameters.z_h=zsarr[k];         // heating redshift
                
                string addnm=".k_"+int_to_string(k, 3)+parameters.addname;
                vector<double> results;
                
				Solve_Thermalization_Problem(parameters.xmin, parameters.xmax,
                                             parameters.zstart, parameters.zend,
                                             parameters.Te_mode, parameters.f_ann,
                                             parameters.z_h,
                                             parameters.npts, cosmos,
                                             parameters.path, addnm, results);
            }
        }

        //===================================================================================
        //
        // do delta-function injection in nu and z for specified case
        //
        // added 19.12.2013
        //===================================================================================
        else if(parameters.Te_mode==9)
        {
            Do_careful_initial_part();  // Do not run extra finely at the beginning
            No_temperature_shift();

            parameters.zend=200.0;

            string addnm=parameters.addname;
            vector<double> results;

            Solve_Thermalization_Problem(parameters.xmin, parameters.xmax,
                                         parameters.zstart, parameters.zend,
                                         parameters.Te_mode, parameters.f_ann,
                                         parameters.z_h,
                                         parameters.npts, cosmos,
                                         parameters.path, addnm, results);
        }
    }
    
    //===================================================================================
    //
    // do delta-function injection in nu and z Greens function
    //
    // added 19.12.2013
    //===================================================================================
    else if(mode=="Greens_nu")
    {
        parameters.zend=200.0;
        parameters.Te_mode=9;
        parameters.f_ann=-1.0e-8;
        
        string addnm=parameters.addname;
        vector<double> results;
        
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
        
        for(int k=nx0-1; k>=0; k--)
        {
            results.clear();
            //string addnmk=x0starr[k]+addnm;
            string addnmk=int_to_string(k)+addnm;
            double xlow=parameters.xmin, xup=parameters.xmax;
            
            /*if(parameters.zstart<=5.0e+4)
             {
             double yest=4.84e-11*pow(parameters.zstart, 2);
             double fac=2.0*sqrt(log(2.0)*yest);
             xlow=max(parameters.xmin, x0arr[k]*exp(-10.0*fac));
             xup=min(parameters.xmax, x0arr[k]*exp(10.0*fac));
             }
             */
            Solve_Thermalization_Problem(xlow, xup,
                                         parameters.zstart, parameters.zend,
                                         parameters.Te_mode, parameters.f_ann,
                                         x0arr[k],
                                         parameters.npts, cosmos,
                                         parameters.path, addnmk, results);
            
            ofile << scientific << x0arr[k] << " " << results[1] << " " << results[2]
                                            << " " << results[3] << " " << results[4]
                                            << " " << results[2]/results[1]
                                            << " " << 1.401*x0arr[k]*0.3702*results[3] << endl;
        }
        
        ofile.close();
    }
    
    else if(mode=="Greens_nu_z")
    {
        parameters.zend=200.0;
        parameters.Te_mode=9;
        parameters.f_ann=-1.0e-7;
        
        string addnm=parameters.addname;
        vector<double> results;
        
        int nx0=14;
        double zarr[14]={5.0e+3, 1.0e+4, 2.0e+4, 3.0e+4, 4.0e+4, 5.0e+4,
                         6.0e+4, 7.0e+4, 8.0e+4, 9.0e+4, 1.0e+5, 1.5e+5,
                         2.0e+5, 3.0e+5};
        
        string zstarr[14]={".zi_5.0e+3", ".zi_1.0e+4", ".zi_2.0e+4", ".zi_3.0e+4", ".zi_4.0e+4", ".zi_5.0e+4",
                           ".zi_6.0e+4", ".zi_7.0e+4", ".zi_8.0e+4", ".zi_9.0e+4", ".zi_1.0e+5", ".zi_1.5e+5",
                           ".zi_2.0e+5", ".zi_3.0e+5"};
        
        ofstream ofile((parameters.path+"Jfunc_x0"+addnm).c_str());
        ofile.precision(16);
        
        for(int k=0; k<nx0; k++)
        //for(int k=11; k<12; k++)
        //for(int k=1; k<2; k++)
        {
            results.clear();
            string addnmk=zstarr[k]+addnm;
            double xlow=parameters.xmin, xup=parameters.xmax;
            
            Solve_Thermalization_Problem(xlow, xup,
                                         zarr[k], parameters.zend,
                                         parameters.Te_mode, parameters.f_ann,
                                         parameters.z_h,
                                         parameters.npts, cosmos,
                                         parameters.path, addnmk, results);
            
            ofile << scientific << zarr[k] << " " << results[1] << " " << results[2]
                                           << " " << results[3] << " " << results[4]
                                           << " " << results[2]/results[1] << endl;
        }
        
        ofile.close();
    }
    
    else if(mode=="Aniso_sing")
    {
        print_message(" Starting perturbation computation");
        
        parameters.path+=parameters.addname;
        int lmax=parameters.Te_mode;
        double nS=parameters.f_ann;
        double n_run=parameters.z_h;
        
        cout << lmax << " " << nS << " " << n_run << endl;
        
        Anisotropies Aniso(nS, n_run, cosmos);
        
        Aniso.set_perturbation_mode(parameters.pertmode);

        cout << parameters.path << endl;
        wait_f_r();
        
//        Aniso.solve_anisotropy(parameters.path, parameters.zstart, parameters.zend, 0.1, 12, 25);
//        Aniso.solve_anisotropy(parameters.path, parameters.zstart, parameters.zend, 0.1, 80, 80);
//        Aniso.solve_anisotropy(parameters.path, parameters.zstart, parameters.zend, 2.154, 12, 25);
//        Aniso.solve_anisotropy(parameters.path, parameters.zstart, parameters.zend, 0.05, 12, 25);
//        Aniso.solve_anisotropy(parameters.path, parameters.zstart, parameters.zend, 1.0e+5, 12, 25);
        Aniso.solve_anisotropy(parameters.path, parameters.zstart, parameters.zend, 1.0e+2, 12, 25);
    }
    
    else if(mode=="Aniso" || mode=="Aniso_fast")
    {
        print_message(" Starting perturbation computation");

        parameters.path+=parameters.addname;
        int lmax=parameters.Te_mode;
        double nS=parameters.f_ann;
        double n_run=parameters.z_h;
        
        cout << " lmax= " << lmax << " nS= " << nS << " nrun= " << n_run << endl << endl;
        cout << " pert_mode = " << parameters.pertmode << endl << endl;
        
        Anisotropies Aniso(nS, n_run, cosmos);

        Aniso.set_perturbation_mode(parameters.pertmode);

        if(mode=="Aniso")   Aniso.solve_anisotropy(parameters.path, 
                                                   parameters.zstart, parameters.zend, 
                                                   parameters.xmin, parameters.xmax, 
                                                   parameters.npts, lmax, lmax);
        else 
            Aniso.solve_anisotropy_fast(parameters.path, 
                                        parameters.zstart, parameters.zend, 
                                        parameters.xmin, parameters.xmax, ending,
                                        parameters.npts, lmax, lmax);
    }
    
    else if(mode=="Aniso_ampl")
    {
        print_message(" Starting perturbation computation for mode amplitude");
        
        parameters.path+=parameters.addname;
        // int lmax=parameters.Te_mode;
        double nS=parameters.f_ann;
        double n_run=parameters.z_h;
        double kref=10.0;

        int nNnu=20;
        double Rnu_min=0.2, Rnu_max=0.6;
        vector<double> Rnu(nNnu);
        init_xarr(Rnu_min, Rnu_max, &Rnu[0], nNnu, 1, 0);

        cout << " k = " << kref << endl;

        Anisotropies AA(nS, n_run, cosmos);
        AA.set_perturbation_mode(parameters.pertmode);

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
            set_cosmology(parameters.cosm_pars, cosmos, 0, 1);
            
            Anisotropies Aniso(nS, n_run, cosmos);
            Aniso.set_perturbation_mode(parameters.pertmode);
            
            parameters.path=path+"."+int_to_string(k, 3);
            Aniso.solve_anisotropy(parameters.path, parameters.zstart, parameters.zend, kref, 12, 25);
            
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

    else if(mode=="Aniso_regs")
    {
        print_message(" Starting perturbation computation for different k-ranges");
        
        parameters.path+=parameters.addname;
        int lmax=parameters.Te_mode;
        double nS=parameters.f_ann;
        double n_run=parameters.z_h;
        
        cout << " lmax= " << lmax << " nS= " << nS << " nrun= " << n_run << endl;
        cout << " pert_mode = " << parameters.pertmode << endl << endl;
        
        Anisotropies Aniso(nS, n_run, cosmos);
        
        Aniso.set_perturbation_mode(parameters.pertmode);
        
        double kmin=1.0e-4;
        int nkp=14, nreg=9;
        if(parameters.pertmode==3 || parameters.pertmode==4) nkp=14;

        for(int r=0; r<nreg; r++)
        {
            Aniso.solve_anisotropy_fast(parameters.path+".reg"+int_to_string(r),
                                        parameters.zstart, parameters.zend,
                                        kmin, kmin*10, ending, 
                                        nkp, lmax, lmax);
        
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
    
    else if(mode=="Approx")
    {
        print_message(" Starting computation for heating approximations");
        parameters.path+="dQdz"+parameters.addname;
        double nS=parameters.f_ann;
        double n_run=parameters.z_h;

        cout << parameters.path << endl;
        wait_f_r();
        
        Anisotropies Aniso(nS, n_run, cosmos);
        Aniso.compute_approximations(parameters.path, parameters.zstart, parameters.zend);
    }    
    
    free_all_splines_JC();
    
    print_message(" Exiting CosmoTherm v1.0");
    
    return 0;
}
//==================================================================================================
//==================================================================================================
