//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <iomanip>
#include <algorithm>
#include <utility>
#include <unordered_set>

#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int_distribution.hpp>

#include "Cosmos.h"
#include "ODE_solver.h"
#include "routines.h"
#include "Integration_routines.h"

#include "freq_hierarchy.hpp"
#include "Source_functions.hpp"
#include "spectral_shapes.hpp"

#include "ODE_defs_aniso.hpp"
#include "ODE_defs_aniso_deltae.hpp"
#include "ODE_defs_yn.hpp"
#include "ODE_defs_yn_aniso.hpp"
#include "ODE_defs_yn_T_aniso.hpp"

using bspline  = boost::math::interpolators::cardinal_cubic_b_spline<double>;

//============================================================================//
// Helper functions
//============================================================================//
double kD_Mpc_from_z(double z)
{
    return 4.0e-6*pow(1.0+z, 3.0/2.0);
}

// These two helpers are retained for possible future use. No current run calls
// the two-argument full_aniso_z_range(); this z_from_kD_Mpc() is used only by it.
// FH runs use their configured redshift limits; anisotropy drivers use the
// overloads in Anisotropies.cpp that accept Parameters_from_initfile*.
double z_from_kD_Mpc(double kD_Mpc) // kD damping scale in Mpc^-1
{
    return pow(kD_Mpc/4.0e-6, 2.0/3.0);
}

pair<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr)
{
    double H0_Mpc = cosm_ptr->Get_H0()*const_Mpc/const_cl;
    double Om_m   = cosm_ptr->Get_O_m();
    double Om_rel = cosm_ptr->Get_O_rel();

    //init_xarr(params->SPDE_pars.zs, params->SPDE_pars.ze, &zvec[0], params->zpts, 1, 0);
    double eta_s = 0.05/k_Mpc;
    double zs = 1.0 / (0.25*pow(eta_s*H0_Mpc, 2.0)*Om_m + eta_s*H0_Mpc*pow(Om_rel, 0.5)) - 1.0;
    double ze = z_from_kD_Mpc(k_Mpc/10.0);
    if (k_Mpc < 0.1) ze = 0.01;
    return make_pair(zs, ze);
}

string PS_request_to_string(PS_request r)
{

    if (r==T) return "T";
    if (r==mu) return "mu";
    if (r==y) return "y";
    if (r==E) return "E";
    if (r==r1) return "r1";
    if (r==r2) return "r2";
    if (r==r3) return "r3";
    if (r==r4) return "r4";
    if (r==r5) return "r5";
    if (r==r6) return "r6";
    if (r==B) return "B";
    if (r==T_corr) return "T_corr";

    throw_error("PS_request_to_string", "Request not names");
    return "";
}

//============================================================================//
// FH_solver class
//============================================================================//
// ODE definition //
void FH_solver::set_ode_def(FH_ODE_def* new_ode_def)
{
    delete ode_def;
    ode_def = new_ode_def;
}

// Run solver //
void FH_solver::solve_system(const double& z_start, const double& z_crit, const double& z_end, const int& zpts)
{
    //========================================================================//
    // Solver memory
    //========================================================================//
    ODE_solver::ODE_Solver_data ODE_Solver_info;
    ODE_Solver_info.p = ode_def;
    ODE_Solver_info.LA_solver="Gaussian";
    //ODE_Solver_info.LA_solver="Gaussian-GSL";
    //ODE_Solver_info.LA_solver="BICG";
    
    //========================================================================//
    // Loop variables
    //========================================================================//
    double dz_min_fac{ 1.0e-8 };
    double dz_max_fac{ 5.0 };
    int maxorder{ 5 };

    ode_def->_state.z = z_start;

    vector<double> z_vals;
    init_xarr(z_start, z_end, z_vals, zpts, 1, 0);

    //========================================================================//
    // Initialise perturbation
    //========================================================================//
    ODE_Solver_info.reset_Solver_Info();
    //ODE_Solver_info.check_Jacobian(z_start, 0.1); // useful for debugging...
    ODE_Solver_set_up_solution_and_memory(ode_def->_state, ode_def->tolerance,
                                          ODE_Solver_info,
                                          [](int* neq, double* z, double* y, double* f, int col, void* p)
                                            { ((FH_ODE_def*) p)->def_ODE(*neq, *z, y, f, col); },
                                          ode_def->num_jac);  // 1 == numerical jacobian

    //========================================================================//
    // Main loop
    //========================================================================//
    notify(solver_start);
    for (int i{1}; i<zpts; ++i)
    {
        double Dz_min=    dz_min_fac*fabs(z_vals[i-1] - z_vals[i]);
        double Dz_max=min(dz_max_fac*fabs(z_vals[i-1] - z_vals[i]), fabs(check_Dz(z_vals[i-1])));
        
        if(!check_stop() && z_vals[i]>=z_crit) // stop solving for z<zcrit
            ODE_Solver_Solve_history_PDE_ODE_OAE(z_vals[i-1], z_vals[i], z_crit,
                                                 Dz_min, Dz_max,
                                                 ode_def->_state, ODE_Solver_info,
                                                 ode_def->number_eqs-ode_def->nOAE, ode_def->nOAE, maxorder);
        else ode_def->_state.z=z_vals[i];

        notify(solver_step);
    }
    notify(solver_finished);

    // Clear memory and free structures
    ODE_Solver_info.clear();
    z_vals.clear();

    return;
}

void FH_solver::solve_system(const double& z_start, const double& z_end, const int& zpts)
{
    solve_system(z_start, z_end, z_end, zpts);
}

//============================================================================//
// FH macro runs
//============================================================================//
Heating_function* create_heating_function(Parameters_from_initfile* params, Cosmos* cosm)
{
    if (params->FH.heating_mode == "no_heating")
        return new No_heating{};

    if (params->FH.heating_mode == "Gaussian_heating")
        return new Gaussian_heating{params->FH.Drho_rho, params->FH.z_heat,
                                    params->FH.relative_width_heat*params->FH.z_heat};

    if (params->FH.heating_mode == "Decay_heating")
        return new Decay_heating{params->FH.fdm, params->FH.Gamma_X};

    throw_error("FH_module: create_heating_function", "Heating mode not recognised");

    // Useless return to make compiler stop crying...
    return nullptr;
}

Source_function* create_source_function(Parameters_from_initfile* params, Cosmos* cosm, double k_in, int yn_max)
{
    if (params->FH.source_mode == "no_source")
        return new No_Source{yn_max};

    if (params->FH.source_mode == "Dp_p_conversion")
        return new Photon_Darkphoton_conversion{ params->FH.zcon, params->FH.m_dp,
                                                 params->FH.eps_dp, params->FH.gamma_dp,
                                                 params->FH.relative_width_heat,
                                                 *cosm, params->FH.Xe_evol, yn_max };
    
    if (params->FH.source_mode == "Inject_T_shift")
        return new Inject_Temperature_shift{ params->FH.zcon,
                                             params->FH.relative_width_heat,
                                             params->FH.Drho_rho,
                                             params->FH.model,
                                             params->FH.beta, params->FH.zstart,
                                             *cosm, yn_max };

    if (params->FH.source_mode == "Acoustic_heating")
        return new Anisotropic_dissipation{ *(params->FH.HH), params->FH.fNL, k_in,
                                              params->FH.damping_lmax, yn_max,
                                              params->FH.dissipation_mode };

    throw_error("FH_module: create_source_function", "Source mode not recognised");
    return nullptr;  // Never reached, but silences compiler warning
}

FH_ODE_def* create_ode_def(Parameters_from_initfile* params, Cosmos* cosm)
{
    return create_ode_def(params, cosm, params->FH.ksing);
}

FH_ODE_def* create_ode_def(Parameters_from_initfile* params, Cosmos* cosm, double k_in)
{
    if (params->FH.ode_def == "yn_system")
    {
        yn_system_pars p;
        p.n_max       =params->FH.yn_max;
        p.xc_treatment=params->FH.xc_treatment;
        p.initial_distortion=params->FH.initial_distortion;

        yn_system* rval = new yn_system{cosm, p};
        
        rval->set_heating(create_heating_function(params, cosm)); 
        rval->set_source(create_source_function(params, cosm, k_in, p.n_max));
        rval->set_initial_spectrum(params->FH.zs);

        return rval;
    }

    if (params->FH.ode_def == "aniso_system")
    {
        aniso_system_pars p;
        p.ell_max_nu   =params->FH.ell_max_neutrino;
        p.ell_max_T    =params->FH.ell_max_theta;
        p.include_pol  =params->FH.include_pol;

        p.delta_e_model=params->FH.delta_e_model;
        p.stat_model   =params->FH.stat_model;
        p.zeta_r       =params->FH.zeta_r;
        p.Deta_r       =params->FH.Deta_r;
        p.Deta_r_rs    =params->FH.Deta_r_rs;
        p.tau_r        =params->FH.tau_r;
        p.sigma_r      =params->FH.sigma_r;
        p.gamma        =params->FH.gamma;
        p.include_DXe  =params->FH.include_DXe;

        aniso_system* rval = new aniso_system{cosm, k_in, p};
        
        rval->set_initial_conditions(params->FH.zs, params->FH.pert_mode);
        return rval;
    }

    if (params->FH.ode_def == "aniso_system_deltae")
    {
        aniso_system_deltae_pars p;
        p.ell_max_nu   =params->FH.ell_max_neutrino;
        p.ell_max_T    =params->FH.ell_max_theta;
        p.include_pol  =params->FH.include_pol;

        p.delta_e_model=params->FH.delta_e_model;
        p.stat_model   =params->FH.stat_model;
        p.zeta_r       =params->FH.zeta_r;
        p.Deta_r       =params->FH.Deta_r;
        p.Deta_r_rs    =params->FH.Deta_r_rs;
        p.tau_r        =params->FH.tau_r;
        p.sigma_r      =params->FH.sigma_r;
        p.gamma        =params->FH.gamma;
        p.pmax         =params->FH.p_max_moments;
        p.moment_model =params->FH.moment_model;
        p.include_DXe  =params->FH.include_DXe;

        aniso_system_deltae* rval = new aniso_system_deltae{cosm, k_in, p};
        
        rval->set_initial_conditions(params->FH.zs, "adiabatic");
        return rval;
    }

    if (params->FH.ode_def == "yn_aniso_system")
    {
        yn_aniso_system_pars p;
        p.n_max        =params->FH.yn_max;
        p.xc_treatment =params->FH.xc_treatment;
        p.initial_distortion=params->FH.initial_distortion;

        p.ell_max_nu   =params->FH.ell_max_neutrino;
        p.ell_max_T    =params->FH.ell_max_theta;
        p.include_pol  =params->FH.include_pol;
        p.ell_max_FH   =params->FH.ell_max_FH;
        
        p.perturbed_heating =params->FH.perturbed_heating;
        p.perturbed_therm_em=params->FH.perturbed_therm_em;
        p.perturbed_therm_sc=params->FH.perturbed_therm_sc;
        p.Potential_driving =params->FH.Potential_driving;
        p.Doppler_driving   =params->FH.Doppler_driving;
                                                    
        yn_aniso_system* rval = new yn_aniso_system{cosm, k_in, p};

        rval->set_heating(create_heating_function(params, cosm)); 
        rval->set_source(create_source_function(params, cosm, k_in, p.n_max));
        rval->set_adiabatic(params->FH.zs);
        return rval;
    }

    if (params->FH.ode_def == "yn_T_aniso_system")
    {
        yn_T_aniso_system_pars p;
        p.n_max        =params->FH.yn_max;
        p.xc_treatment =params->FH.xc_treatment;
        p.initial_distortion=params->FH.initial_distortion;

        p.ell_max_nu   =params->FH.ell_max_neutrino;
        p.ell_max_T    =params->FH.ell_max_theta;
        p.include_pol  =params->FH.include_pol;
        p.ell_max_FH   =params->FH.ell_max_FH;

        p.perturbed_heating =params->FH.perturbed_heating;
        p.perturbed_therm_em=params->FH.perturbed_therm_em;
        p.perturbed_therm_sc=params->FH.perturbed_therm_sc;
        p.Potential_driving =params->FH.Potential_driving;
        p.Doppler_driving   =params->FH.Doppler_driving;
        p.calc_corrs        =params->FH.calc_corrs;
        p.kinematic_corrs   =params->FH.kinematic_corrs;
        p.PS_tight_coupling =params->FH.PS_tight_coupling;

        yn_T_aniso_system* rval = new yn_T_aniso_system{cosm, k_in, p};

        rval->set_heating(create_heating_function(params, cosm));
        rval->set_source(create_source_function(params, cosm, k_in, p.n_max));
        rval->set_adiabatic(params->FH.zs);
        return rval;
    }

    if (params->FH.ode_def == "aniso_system_tensor")
    {
        aniso_system_tensor_pars p;
        p.ell_max   =params->FH.ell_max_theta;

        aniso_system_tensor* rval = new aniso_system_tensor{cosm, k_in, p};
        
        rval->set_initial_conditions(params->FH.zs, params->FH.pert_mode);
        return rval;
    }

    throw_error("FH_module: create_ode_def", "ODE type not recognised");

    // Useless return to make compiler stop crying...
    return nullptr;
}

//======================================================================================================
// to set uniform file labels
//======================================================================================================
string set_file_label(const Parameters_from_initfile* params)
{
    // set labels according to case
    string label="";

    if(params->FH.ode_def=="aniso_system")
    {
        label="_lmax"+int_to_string(params->FH.ell_max_theta);

        if(params->FH.delta_e_model!="none")
            label+="."+params->FH.delta_e_model;
    }

    if(params->FH.ode_def=="aniso_system_deltae")
    {
        label="_lmax"+int_to_string(params->FH.ell_max_theta)+
              "_pmax"+int_to_string(params->FH.p_max_moments);

        if(params->FH.delta_e_model!="none")
            label+="_"+params->FH.delta_e_model;
    }

    if(params->FH.ode_def=="yn_system")
    {
        label="_ymax"+int_to_string(params->FH.yn_max);
    }
        
    if(params->FH.ode_def=="yn_aniso_system")
    {
        label ="_ymax"+int_to_string(params->FH.yn_max);
        label+="_lmax"+int_to_string(params->FH.ell_max_theta);
    }

    if(params->FH.ode_def=="yn_T_aniso_system")
    {
        label ="_ymax"+int_to_string(params->FH.yn_max);
        label+="_lmax"+int_to_string(params->FH.ell_max_theta);
    }

    if(params->FH.ode_def=="aniso_system_tensor")
    {
        label="_lmax"+int_to_string(params->FH.ell_max_theta);
    }

    // add info about initial conditions for all anisotropic cases
    if(params->FH.ode_def!="yn_system") label+="_"+params->FH.pert_mode;
    
    return label;
}

string create_path(const Parameters_from_initfile* params)
{
    // FH can be called directly (for example through Python), without the
    // thermalization setup having created the configured output root first.
    if(!params->path.empty())
        create_directory_if_it_does_not_exist(params->path, 1);
    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);
    
    if(params->FH.ode_def!="")
    {
        path+="./"+params->FH.ode_def+"/";
        create_directory_if_it_does_not_exist(path, 1);
    }

    return path;
}

//======================================================================================================
// single k-mode
//======================================================================================================
void FH_sing_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    FH_solver* solver = new FH_solver{ create_ode_def(params, cosm) };

    // Pointer needed to keep observers in this scope
    vector<FH_Observer*> observers;

    string path=create_path(params);
    string label=set_file_label(params);

    // prepare outputs
    if (params->FH.screen_print)
        observers.push_back(new FH_screen_update{solver});

    if (params->FH.state_file)
    {
        if(params->FH.ode_def!="aniso_system_tensor")
            observers.push_back(new FH_full_state_observer{solver, path + "full_state" + params->addname + label});
        
        observers.push_back(new FH_custom_state_observer{solver, path, label, params->addname, params->FH.custom_outputs});
    }
        
    if (params->FH.spectrum_file && params->FH.ode_def.compare(0, 5, "aniso")!=0) // JC no spectrum output for aniso_systems
    {
        observers.push_back(new FH_full_spectrum_observer{solver,
                                                          path + "full_spectrum" + params->addname + label,
                                                          params->FH.M_treatment});
        //observers.push_back(new FH_final_spectrum_observer{path + "final_spectrum" + params->addname + label,
        //                                                     params->FH.M_treatment});
    }

    //observers.push_back(new FH_LOS_mediator(solver));

    solver->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);

    delete solver;
    for (auto o : observers) delete o;
    observers.clear();
}

//======================================================================================================
// multiple k-modes at final redshift
//======================================================================================================
void FH_final_k_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    // Even spacing in logk space
    vector<double> kvec;
    init_xarr(params->FH.kmin, params->FH.kmax, kvec, params->FH.kpts, 1, 0);

    vector<FH_solver*> solvers;
    vector<vector<FH_Observer*>> observers(params->FH.kpts);

    string path=create_path(params);
    string label=set_file_label(params);

    for (int i=0; i<params->FH.kpts; ++i)
    {
        solvers.push_back(new FH_solver{create_ode_def(params, cosm, kvec[i])});

        string add="_" + int_to_string(i, 4) + params->addname;

        if (params->FH.state_file)
            observers[i].push_back(new FH_full_state_observer{solvers[i], path + "full_state" + add});
            
        if(params->FH.state_file)
            observers[i].push_back(new FH_custom_state_observer{solvers[i], path, "", add, params->FH.custom_outputs});
    }

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(dynamic), shared(cout, params, kvec, solvers)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        //cout << " k= " << kvec[i]<< endl;
        solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
    }

#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif

    string fname=path + "custom_all_final" + params->addname;
    ofstream ofile(fname.c_str());
    ofile.precision(6);

    for (int i=0; i<(int)kvec.size(); i++)
    {
        ofile << kvec[i] << " ";

        for(int k=1; k<(int)observers[i].back()->Get_last_observation().size(); k++)
            ofile << observers[i].back()->Get_last_observation()[k] << " ";

        ofile << endl;
    }
    ofile.close();

    kvec.clear();

    for (auto s : solvers)
        delete s;
    solvers.clear();

    for (int i=0; i<params->FH.kpts; ++i)
        for (auto o : observers[i])
            delete o;
    
    observers.clear();
}

//======================================================================================================
// multiple k-modes
//======================================================================================================
void FH_batch_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    // Even spacing in logk space
    vector<double> kvec;
    init_xarr(params->FH.kmin, params->FH.kmax, kvec, params->FH.kpts, 1, 0);

    vector<FH_solver*> solvers;
    vector<FH_Observer*> observers;

    string path=create_path(params);
    FH_transfer_dump transfer_dump(path + "Transfer" + params->addname);

    cout << " Creating solvers" << flush << "\033[25G";

    for (int i=0; i<params->FH.kpts; ++i)
    {
        if ((i+1)%10 == 0)
            cout << " " << i+1 << "/" << kvec.size() << flush << "\033[0E" << "\033[25G";

        solvers.push_back(new FH_solver{create_ode_def(params, cosm, kvec[i])});

        if (params->FH.state_file)
            observers.push_back(new FH_full_state_observer{solvers[i], path + "full_state" + params->addname + to_string(i)});

        if (params->FH.spectrum_file && params->FH.ode_def.compare(0, 5, "aniso")!=0)
            observers.push_back(new FH_full_spectrum_observer{solvers[i],
                                                              path + "full_spectrum" + params->addname + to_string(i),
                                                              params->FH.M_treatment});

        transfer_dump.add_subject(solvers[i], kvec[i]);
    }

    cout << "\033[0E" << "\033[K" << flush;

    cout << " Running solvers" << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(cout, params, kvec, solvers)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%10 == 0)
            cout << " " << i+1 << "/" << kvec.size() << flush << "\033[0E" << "\033[25G";

        solvers[i]->solve_system(params->FH.zs, params->FH.zc, params->FH.ze, params->FH.zpts);
    }

    cout << "\033[0E" << "\033[K" << flush;

    kvec.clear();

    for (auto s : solvers)
        delete s;
    solvers.clear();

    for (auto o : observers)
        delete o;
    observers.clear();
}

//======================================================================================================
// final states
//======================================================================================================
void FH_finalstate_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=create_path(params);

    FH_final_state_observer* final_state_recorder = (params->FH.state_file) ? new FH_final_state_observer{path + "final_state" + params->addname} : nullptr;
    FH_final_spectrum_observer* final_state_freq_recorder = (params->FH.spectrum_file) ? new FH_final_spectrum_observer{path + "final_spectrum" + params->addname, params->FH.M_treatment} : nullptr;

    size_t pts { 256 };
    vector<double> gauss_means(pts);
    init_xarr(1e7, 2e3, &gauss_means[0], pts, 1, 0);

    vector<FH_solver*> solvers;
    for (size_t i{0}; i<pts; ++i)
    {
        params->FH.z_heat = gauss_means[i];
        solvers.push_back( new FH_solver{ create_ode_def(params, cosm) } );
        if (final_state_recorder)
            final_state_recorder->add_subject(solvers[i], gauss_means[i]);
        if (final_state_freq_recorder)
            final_state_freq_recorder->add_subject(solvers[i], gauss_means[i]);
    }

    #ifdef OPENMP_ACTIVATED
    #pragma omp parallel for default(none), schedule(dynamic, 1), \
        shared(solvers, pts, gauss_means, params)
    #endif
    for (size_t i=0; i<pts; ++i)
    {
        // Generalise this? --> yes! JC
        solvers[i]->solve_system(gauss_means[i]*(1.0+6.0*params->FH.relative_width_heat),
                                 gauss_means[i]*(1.0-6.0*params->FH.relative_width_heat), 6000);
        solvers[i]->solve_system(gauss_means[i]*(1.0-6.0*params->FH.relative_width_heat), 1, 2000);
    }

    for (size_t i{0}; i<pts; ++i) delete solvers[i];
    solvers.clear();

    delete final_state_recorder;
    delete final_state_freq_recorder;
}

//======================================================================================================
// Macro to produce database for sources
//======================================================================================================
void FH_Database_macro(const Parameters_from_initfile& params, Cosmos* cosm)
{
    Parameters_from_initfile p=params;

    p.FH.zs=1.0e+11;
    p.FH.ze=1.0e+2;
    p.FH.zpts=400*log10(p.FH.zs/p.FH.ze);
    p.FH.screen_print=0;
    //p.FH.show();

    //--------------------------------------------------------------------------------
    // create transfer function database
    //--------------------------------------------------------------------------------
    double kmin=1.0e-4, kmax=1.0e+2;
    int nkint=25*log10(kmax/kmin);
    vector<double> kTint;
    init_xarr(kmin, kmax, kTint, nkint+1, 1, 0);
    
    cout << "\n Setup in k:" << endl;
    vector<double> kvec;
    for(int nk=0; nk<nkint; nk++)
    {
        // set critical redshift for solver to stop
        // get rough zD when k~kD = 4.0e-6*(1.0+z)^1.5
        double zcrit=max(1.0e+3, pow(kTint[nk]/4.0e-6/5.0, 2.0/3.0));
        zcrit=(zcrit>1.0e+3 ? zcrit : p.FH.ze);

        // set k-resolution
        double eta_c=cosm->eta(zcrit)/const_Mpc; // eta in Mpc
        double Dketal=(kTint[nk+1]-kTint[nk])*eta_c;
        int kpts=max(2, 8.0*Dketal/PI);
        
        // Even spacing in logk space
        vector<double> dumv;
        init_xarr(kTint[nk], kTint[nk+1], dumv, kpts, 0, 0);

        cout << " Interval " << nk << "\t" << scientific
             << kTint[nk] << "\t" << kTint[nk+1]
             << "\t kpts " << kpts << "\t zcrit= " << zcrit << endl;
        
        if(kvec.size()>0) kvec.pop_back();
        
        for(int ik=0; ik<(int)dumv.size(); ik++) kvec.push_back(dumv[ik]);
    }
    cout << " Total number of k-values = " << kvec.size() << endl << endl;
    
    //--------------------------------------------------------------------------------
    // setup solvers
    //--------------------------------------------------------------------------------
    vector<FH_solver*> solvers;
    string path=(string)THERMALIZEPATH+"./Transfer_Database/";
    if(check_if_dir_exists(path)) throw_error("FH_Database_macro", "make sure to move existing database", 2);
    create_directory_if_it_does_not_exist(path, 1);
    FH_transfer_dump transfer_dump(path);

    cout << "\n Creating solvers" << flush << "\033[25G";

    for (int i=0; i<(int)kvec.size(); ++i)
    {
        if ((i+1)%10 == 0)
            cout << " " << i+1 << "/" << kvec.size() << flush << "\033[0E" << "\033[25G";
        
        solvers.push_back(new FH_solver{create_ode_def(&p, cosm, kvec[i])});

        transfer_dump.add_subject(solvers[i], kvec[i]);
    }

    cout << "\033[K" << " --> Done " << endl;

    cout << " Running solvers" << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(cout, p, kvec, solvers)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%10 == 0)
            cout << " " << i+1 << "/" << kvec.size() << flush << "\033[0E" << "\033[25G";

        // set critical redshift for solver to stop
        // get rough zD when k~kD = 4.0e-6*(1.0+z)^1.5
        double zcrit=max(1.0e+3, pow(kvec[i]/4.0e-6/5.0, 2.0/3.0));
        p.FH.zc=(zcrit>1.0e+3 ? zcrit : p.FH.ze);

        solvers[i]->solve_system(p.FH.zs, p.FH.zc, p.FH.ze, p.FH.zpts);
    }

    cout << "\033[K" << " --> Done " << endl << endl;

    kvec.clear();

    for (auto s : solvers)
        delete s;
    solvers.clear();
}

//======================================================================================================
//
// Power spectrum macros
//
//======================================================================================================
#include "./freq_hierarchy_PS_macros.cpp"
