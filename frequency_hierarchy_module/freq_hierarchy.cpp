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

#include <boost/math/special_functions/bessel.hpp>
#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int_distribution.hpp>

#include "freq_hierarchy.hpp"
#include "Source_functions.hpp"
#include "spectral_shapes.hpp"

// Global path for frequency hierarchy matrices (single definition)
std::string Komp_data = "frequency_hierarchy_module/matrices-v2.0/";

#include "ODE_defs_aniso.hpp"
#include "ODE_defs_aniso_deltae.hpp"
#include "ODE_defs_yn.hpp"
#include "ODE_defs_yn_aniso.hpp"
#include "routines.h"
#include "Integration_routines.h"

//============================================================================//
// Helper functions
//============================================================================//
double kD_Mpc_from_z(double z)
{
    return 4.0e-6*pow(1.0+z, 3.0/2.0);
}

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

vector<vector<double>> FH_read_matrix(string fname)
{
    ifstream ifile{ fname.c_str() };
    if(!ifile) throw_error("FH_read_matrix", "Unable to open input file " + fname, 1);

    vector<vector<double>> rval;

    string line;
    while (getline(ifile, line))
    {
        stringstream ss{line};
        double temp;
        vector<double> row;
        while (ss >> temp)
            row.push_back(temp);
        rval.push_back(row);
    }

    ifile.close();
    return rval;
}

vector<double> M_dot_V(const vector<vector<double>>& mat, const vector<double>& vec)
{
    //if (mat[0].size() != vec.size())
    //    throw_error("", "This happened", 1);

    vector<double> rval(mat.size(), 0.0);
    for (size_t i{0}; i<mat.size(); ++i)
    {
        for (size_t j{0}; j<mat[i].size(); ++j)
        {
            rval[i] += mat[i][j] * vec[j];
        }
    }

    return rval;
}

ostream& operator<<(ostream& os, const vector<vector<double>>& mat)
{
    for (size_t i{0}; i<mat.size(); ++i)
    {
        if (i == 0) os << " / ";
        else if (i+1 == mat.size()) os << " \\ ";
        else os << "|  ";

        for (size_t j{0}; j<mat[i].size(); ++j)
            os << left << setw(14) << setprecision(8) << mat[i][j];

        if (i == 0) os << "\\ ";
        else if (i+1 == mat.size()) os << "/ ";
        else os << " |";

        if (i+1!=mat.size()) os << endl;
    }
    return os;
}

//============================================================================//
// Bessel constants
//============================================================================//
vector<int> FH_bessel::ell_generator(int Dl_high)
{
    vector<int> rval;
    int val = 2;
    while (val<ellmax)
    {
        rval.push_back(val);
        val += 1 + min(Dl_high, (int)(val/10));
    }

    rval.push_back(ellmax);
    return rval;
}

double FH_bessel::j_ell(int ell, double x)
{
    return bessel_cache::get_instance()[ell](x);
    //return boost::math::sph_bessel(ell, x);
}

double FH_bessel::j_ell_10(int ell, double x) // == d_x j_ell(x)
{
    double dell = 1.0*ell;
    return -bessel_cache::get_instance()[ell+1](x) + dell/x*bessel_cache::get_instance()[ell](x);
    //return -boost::math::sph_bessel(ell+1, x) + dell/x*boost::math::sph_bessel(ell, x);
}

double FH_bessel::j_ell_20(int ell, double x) // == (3 d^2_x j_ell(x) + j_ell(x))/2
{
    double dell = 1.0*ell;
    return (3.0*dell*(dell-1.0)/2.0/x/x-1.0)*bessel_cache::get_instance()[ell](x) + 3.0/x*bessel_cache::get_instance()[ell+1](x);
    //return (3.0*dell*(dell-1.0)/2.0/x/x-1.0)*boost::math::sph_bessel(ell, x) + 3.0/x*boost::math::sph_bessel(ell+1, x);
}

double FH_bessel::j_ell_22(int ell, double x) // see Hu & White, 1997
{
    double dell = 1.0*ell;
    double fac = (dell+2.0)*(dell+1.0)*(dell)*(dell-1.0);
    return pow(3.0/8.0*fac, 0.5)/x/x*bessel_cache::get_instance()[ell](x);
}

void bessel_cache::initialise()
{
    //------------------------------------------------------------------------------------------
    // TODO: one can save the j_ell(x) into a file for the first time this is called and then
    // TODO: simply load the results for the next time. This should be a lot faster
    //------------------------------------------------------------------------------------------
    unordered_set<int> ells;
    vector<int> ellvec;
    
    for (int ell : FH_bessel::ell_generator())
    {
        ells.insert(ell);
        ells.insert(ell+1);
    }
    
    for (int ell : ells) ellvec.push_back(ell);
    ells.clear();

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(ellvec)
#endif
    for (int ell : ellvec)
    {
        if (is_in(ell, cache)) continue;

        vector<double> ketavec;
        for (int i=0; i<steps; ++i)
        {
            double x = keta_min + (double)i*stepsize;
            ketavec.push_back(boost::math::sph_bessel(ell, x));
        }
        
        boost::math::interpolators::cardinal_cubic_b_spline<double> spl(ketavec.begin(), ketavec.end(), keta_min, stepsize);

#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
        cache[ell] = spl;
    }
}

void bessel_cache::verify()
{
    boost::random::mt19937 gen;
    boost::random::uniform_int_distribution<> dist(0, 100'000);
    for (auto k_v : cache)
    {
        for (int i=0; i<20; ++i)
        {
            double x = keta_min + dist(gen)/100'000.0*(keta_max-keta_min);
            cout << k_v.second(x) << ",\t" << boost::math::sph_bessel(k_v.first, x) << endl;
        }
    }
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

    throw_error("PS_request_to_string", "Request not names");
    return "";
}

//============================================================================//
// spline_cache class
//============================================================================//
void spline_cache::initialise(Cosmos& cosm)
{
    //========================================================================//
    // load information from cosmology object
    //========================================================================//
    vector<double> lz_vals(points, 0.0);
    vector<double> eta_vals(points, 0.0);
    vector<double> ltcos_vals(points, 0.0);
    vector<double> ltau_C(points, 0.0);
    vector<double> ldtau_C_deta(points, 0.0);
    vector<double> lr_s(points, 0.0);

    for (size_t i=0; i<points; ++i)
    {
        lz_vals[i] = lz_min + stepsize*(double)i;
        double z = exp(lz_vals[i]);
        eta_vals[i] = cosm.eta(z)/const_Mpc;
        ltcos_vals[i] = log(cosm.t(z));
        ltau_C[i] = log(cosm.tau_C(z));
        ldtau_C_deta[i] = log(cosm.dtau_deta(z)*const_Mpc);
        lr_s[i] = log(cosm.r_s(z));
    }

    splines["eta"] = bspline(eta_vals.begin(), eta_vals.end(), lz_min, stepsize);
    splines["tcos"] = bspline(ltcos_vals.begin(), ltcos_vals.end(), lz_min, stepsize);
    splines["tau"] = bspline(ltau_C.begin(), ltau_C.end(), lz_min, stepsize);
    splines["dtau_deta"] = bspline(ldtau_C_deta.begin(), ldtau_C_deta.end(), lz_min, stepsize);
    splines["r_s"] = bspline(lr_s.begin(), lr_s.end(), lz_min, stepsize);

    vector<double> leta_vals(points, 0.0);
    vector<double> z_vals(points, 0.0);
    // Subtract some steps to avoid gsl boundary issues
    double leta_min = log(cosm.eta(exp(lz_max-2.0*stepsize))/const_Mpc);
    double leta_max = log(cosm.eta(exp(lz_min+2.0*stepsize))/const_Mpc);
    double new_stepsize = (leta_max-leta_min)/(double)points;
    gsl_loglin_interp_1d temp_interp;
    temp_interp.update(reverse(eta_vals), reverse(lz_vals));
    for (size_t i=0; i<points; ++i)
    {
        double leta = leta_min + new_stepsize*(double)i;
        leta_vals[i] = leta;
        z_vals[i] = exp(temp_interp.evaluate(exp(leta)));
    }

    splines["eta_to_z"] = bspline(z_vals.begin(), z_vals.end(), leta_min, new_stepsize);

    is_initialised = true;

    //verify(cosm);
}

void spline_cache::verify(Cosmos& cosm)
{
    boost::random::mt19937 gen;
    boost::random::uniform_int_distribution<> dist(0, 100'000);

    //for (int i=0; i<20; ++i)
    //{
    //    double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
    //    cout << eta_to_z(z) << ",\t" << cosm.eta(z)/const_Mpc << endl;
    //}
    cout << "eta:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << eta(z) << ",\t" << cosm.eta(z)/const_Mpc << endl;
    }
    cout << "tcos:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << tcos(z) << ",\t" << cosm.t(z) << endl;
    }
    cout << "tau:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << tau(z) << ",\t" << cosm.tau_C(z) << endl;
    }
    cout << "dtau_deta:" << endl;
    for (int i=0; i<20; ++i)
    {
        double z = exp(lz_min + dist(gen)/100'000.0*(lz_max-lz_min));
        cout << "\t" << dtau_deta(z) << ",\t" << cosm.dtau_deta(z)*const_Mpc << endl;
    }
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
void FH_solver::solve_system(const double& z_start, const double& z_end, const int& zpts)
{
    //========================================================================//
    // Solver memory
    //========================================================================//
    ODE_solver::ODE_Solver_data ODE_Solver_info;
    ODE_Solver_info.p = ode_def;
    ODE_Solver_info.LA_solver="Gaussian";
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
        ODE_Solver_Solve_history_PDE_ODE_OAE(z_vals[i-1], z_vals[i], z_vals[i]/dz_max_fac,
                                             dz_min_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             dz_max_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             ode_def->_state, ODE_Solver_info,
                                             ode_def->number_eqs-ode_def->nOAE, ode_def->nOAE, maxorder);

        notify(solver_step);
    }
    notify(solver_finished);

    // Clear memory and free structures
    ODE_Solver_info.clear();
    z_vals.clear();

    return;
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

    if (params->FH.heating_mode == "Approx_acoustic_heating")
        return new Approx_acoustic_heating{params, cosm};

    throw_error("FH_module: create_heating_function", "Heating mode not recognised");

    // Useless return to make compiler stop crying...
    return nullptr;
}

Source_function* create_source_function(Parameters_from_initfile* params, Cosmos* cosm, int yn_max)
{
    if (params->FH.source_mode == "no_source")
        return new No_Source{yn_max};

    if (params->FH.source_mode == "Dp_p_conversion")
        return new Photon_Darkphoton_conversion{ params->FH.zcon, params->FH.m_dp,
                                                 params->FH.eps_dp, params->FH.gamma_dp,
                                                 *cosm, yn_max };
    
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
        
        yn_system* rval = new yn_system{cosm, p};
        
        rval->set_heating(create_heating_function(params, cosm)); 
        rval->set_source(create_source_function(params, cosm, p.n_max));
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
        rval->set_source(create_source_function(params, cosm, p.n_max));
        rval->set_adiabatic(params->FH.zs);
        return rval;
    }

    throw_error("FH_module: create_ode_def", "ODE type not recognised");

    // Useless return to make compiler stop crying...
    return nullptr;
}

//======================================================================================================
// single k-mode
//======================================================================================================
void FH_sing_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    FH_solver* solver = new FH_solver{ create_ode_def(params, cosm) };

    // Pointer needed to keep observers in this scope
    vector<FH_Observer*> observers;

    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);
    
    // set labels according to case
    string label="_ymax"+int_to_string(params->FH.yn_max);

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
            label+="."+params->FH.delta_e_model;
    }

    // prepare outputs
    if (params->FH.screen_print)
        observers.push_back(new FH_screen_update{solver});

    if (params->FH.state_file)
    {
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

    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);

    for (int i=0; i<params->FH.kpts; ++i)
    {
        solvers.push_back(new FH_solver{create_ode_def(params, cosm, kvec[i])});

        string add="_" + int_to_string(i, 4) + params->addname;

        if (params->FH.state_file)
            observers[i].push_back(new FH_full_state_observer{solvers[i], path + "full_state" + add});
            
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

    string fname=path + "custom_all_final" + params->addname + ".dat";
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

    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);
    FH_transfer_dump transfer_dump(path + params->addname);

    for (int i=0; i<params->FH.kpts; ++i)
    {
        solvers.push_back(new FH_solver{create_ode_def(params, cosm, kvec[i])});

        if (params->FH.state_file)
            observers.push_back(new FH_full_state_observer{solvers[i], path + "full_state" + params->addname + to_string(i)});

        if (params->FH.spectrum_file && params->FH.ode_def.compare(0, 5, "aniso")!=0)
            observers.push_back(new FH_full_spectrum_observer{solvers[i],
                                                              path + "full_spectrum" + params->addname + to_string(i),
                                                              params->FH.M_treatment});

        transfer_dump.add_subject(solvers[i], kvec[i]);
    }

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(cout, params, kvec, solvers)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << kvec.size() << endl;

        solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
    }

    kvec.clear();

    for (auto s : solvers)
        delete s;
    solvers.clear();

    for (auto o : observers)
        delete o;
    observers.clear();
}

void FH_finalstate_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);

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
//
// Power spectrum setup routine
//
//======================================================================================================
void FH_power_spectrum_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    //========================================================================//
    cout << endl << "Initialising Bessel cache" << endl;
    
    bessel_cache::get_instance().initialise();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;

    vector<int> all_ells = FH_bessel::ell_generator(20);
    vector<double> kvals = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_bessel::k_chebyshev_power);

    unordered_map<int, vector<double>> T_ell_k;
    unordered_map<int, vector<double>> E_ell_k;
    unordered_map<int, vector<double>> mu_ell_k;
    unordered_map<int, vector<double>> y_ell_k;
    unordered_map<int, vector<double>> r1_ell_k;
    unordered_map<int, vector<double>> r2_ell_k;
    unordered_map<int, vector<double>> r3_ell_k;
    unordered_map<int, vector<double>> r4_ell_k;
    unordered_map<int, vector<double>> r5_ell_k;
    
    for (int ell : all_ells)
    {
        vector<double> nulls(kvals.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        r1_ell_k[ell] = nulls;
        r2_ell_k[ell] = nulls;
        r3_ell_k[ell] = nulls;
        r4_ell_k[ell] = nulls;
        r5_ell_k[ell] = nulls;
    }
    
    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << endl;
    
    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    
    for (size_t i=0; i<kvals.size(); i++)
    {
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, kvals[i])} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Running solvers over k-values" << endl;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic), \
        shared(cout, params, kvals, cosm, solvers, LOS_mediator_objects)
#endif
    for (size_t i=0; i<kvals.size(); i++)
    {
        if ((i+1)%250 == 0)
            cout << i+1 << "/" << kvals.size()+1 << endl;

        if (kvals[i] < 0.25)
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.zpts);
    }

    for (FH_solver* s : solvers) delete s;
    solvers.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    
    if (LOS_mediator_objects[0]->has_variable(T))
        requests.push_back({T, T_ell_k});
    if (LOS_mediator_objects[0]->has_variable(E))
        requests.push_back({E, E_ell_k});
    if (LOS_mediator_objects[0]->has_variable(mu))
        requests.push_back({mu, mu_ell_k});
    if (LOS_mediator_objects[0]->has_variable(y))
        requests.push_back({y, y_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r1))
        requests.push_back({r1, r1_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r2))
        requests.push_back({r2, r2_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r3))
        requests.push_back({r3, r3_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r4))
        requests.push_back({r4, r4_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r5))
        requests.push_back({r5, r5_ell_k});

    for (auto& [request, data] : requests)
    {
        cout << "Starting request: " << PS_request_to_string(request) << endl;

        //====================================================================//
        cout << "Building sources" << endl;
        
        double eta_min = cosm->eta(FH_bessel::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_bessel::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_bessel::keta_chebyshev_power);

        vector<vector<double>> j00_vals(kvals.size()), j10_vals(kvals.size()), j20_vals(kvals.size()), j22_vals(kvals.size());

        for (size_t kk=0; kk<kvals.size(); ++kk)
        {
            LOS_mediator_objects[kk]->build_interps(request);
            
            for (int ee=0; ee<(int)eta_samples.size(); ++ee)
            {
                double etav=eta_samples[ee];
                j00_vals[kk].push_back(LOS_mediator_objects[kk]->get_j00_source(etav));
                j10_vals[kk].push_back(LOS_mediator_objects[kk]->get_j10_source(etav));
                j20_vals[kk].push_back(LOS_mediator_objects[kk]->get_j20_source(etav));
                j22_vals[kk].push_back(LOS_mediator_objects[kk]->get_j22_source(etav));
            }
        }
        
        cout << "Done!" << endl << endl;
        //====================================================================//

        //====================================================================//
        cout << "Performing bessel integrals" << endl;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, request, data, kvals, all_ells, eta_min, eta_max, eta0, eta_samples, j00_vals, j10_vals, j20_vals, j22_vals)
#endif
        for (size_t kk=0; kk<kvals.size(); ++kk)
        {
            if ((kk+1)%1000 == 0)
                cout << kk+1 << "/" << kvals.size()+1 << " n_eta = " << eta_samples.size()+1 << endl;
            
            double kmpc=kvals[kk];

            for (int ell : all_ells)
            {
                using int_data = pair<vector<double>&, int&>;
                vector<double> integrand_samples(eta_samples.size());
                int sample_index = 0;
                int_data samples = {integrand_samples, sample_index};

                auto integrand = [](double eta, void* p)->double{ int_data *d = (int_data *)p; return d->first[d->second++]; };

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j00_vals[kk][i]*FH_bessel::j_ell(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1, 0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j10_vals[kk][i]*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1, 0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j20_vals[kk][i]*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1, 0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j22_vals[kk][i]*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1, 0);
            }
        }
        cout << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects) delete o;
    LOS_mediator_objects.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << endl;

    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);

    string fname{ path + "power_spectra" + params->addname + ".dat" };
    ofstream ofile{ fname.c_str() };
    if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile  << left << setw(14) << setprecision(8) << "# ell" << " ";

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);

    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            string col = PS_request_to_string(requests[i].first) + "_" + PS_request_to_string(requests[j].first);
            ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    }
    ofile << endl;

    for (int ell : all_ells) XY_ell_results[0].push_back(ell);

    int file_counter = 0;
    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            file_counter++;

            for (int ell : all_ells)
            {
                vector<double> vals;
                for (size_t kk=0; kk<kvals.size(); ++kk)
                {
                    double A_zeta = params->SPDE_pars.def_PDE_vars.A0;
                    double nS     = params->SPDE_pars.def_PDE_vars.nS;
                    double n_run  = params->SPDE_pars.def_PDE_vars.nrun;
                    double k0_Mpc = params->SPDE_pars.def_PDE_vars.k0;
                    double k_k0   = kvals[kk]/k0_Mpc;
                    double Pk = 2.0*PI*PI*pow(kvals[kk], -3.0)*A_zeta*pow(k_k0, nS-1.0+0.5*n_run*log(k_k0));

                    vals.push_back(2.0/PI*pow(kvals[kk], 2.0)*Pk*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }

                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p; return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(params->FH.kmin, params->FH.kmax,
                                                    FH_bessel::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);
                
                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_results[file_counter].push_back(muK2*ell*(ell+1)/2.0/PI*C_TT_ell);
            }
        }
    }

    XY_ell_results = transpose_matrix(XY_ell_results);
    for (const vector<double>& row : XY_ell_results)
    {
        for (const double& val : row)
            ofile << left << setw(14) << setprecision(8) << val << " ";
        ofile << endl;
    }

    ofile.close();
    cout << "Done!" << endl << endl;
}

//======================================================================================================
//
// Power spectrum setup routine with interpolation in k but not eta
//
//======================================================================================================
void FH_power_spectrum_macro_II(Parameters_from_initfile* params, Cosmos* cosm)
{
    //========================================================================//
    cout << endl << "Initialising Bessel cache [setup II]" << endl;
    
    bessel_cache::get_instance().initialise();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;
    
    int source_spl_nk = 500;
    vector<int> all_ells = FH_bessel::ell_generator();
    vector<double> k_dense = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_bessel::k_chebyshev_power);
    vector<double> lkvec;
    {
        double high = log(*max_element(k_dense.begin(), k_dense.end()));
        double low  = log(*min_element(k_dense.begin(), k_dense.end()));
        double step = (high-low)/(double)source_spl_nk;
        for (int i=0; i<source_spl_nk; ++i) lkvec.push_back(low + (double)i*step);
    }
    sort(lkvec.begin(), lkvec.end());

    unordered_map<int, vector<double>> T_ell_k;
    unordered_map<int, vector<double>> E_ell_k;
    unordered_map<int, vector<double>> mu_ell_k;
    unordered_map<int, vector<double>> y_ell_k;
    unordered_map<int, vector<double>> r1_ell_k;
    unordered_map<int, vector<double>> r2_ell_k;
    unordered_map<int, vector<double>> r3_ell_k;
    unordered_map<int, vector<double>> r4_ell_k;
    unordered_map<int, vector<double>> r5_ell_k;
    for (int ell : all_ells)
    {
        vector<double> nulls(k_dense.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        r1_ell_k[ell] = nulls;
        r2_ell_k[ell] = nulls;
        r3_ell_k[ell] = nulls;
        r4_ell_k[ell] = nulls;
        r5_ell_k[ell] = nulls;
    }
    
    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << endl;
    
    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    for (size_t i=0; i<lkvec.size(); i++)
    {
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, exp(lkvec[i]))} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Running solvers" << endl;
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic), \
        shared(cout, params, lkvec, cosm, solvers, LOS_mediator_objects)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << lkvec.size() << endl;

        if (exp(lkvec[i]) < 0.25)
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.zpts);
    }

    for (FH_solver* s : solvers) delete s;
    solvers.clear();

    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    if (LOS_mediator_objects[0]->has_variable(T))
        requests.push_back({T, T_ell_k});
    if (LOS_mediator_objects[0]->has_variable(E))
        requests.push_back({E, E_ell_k});
    if (LOS_mediator_objects[0]->has_variable(mu))
        requests.push_back({mu, mu_ell_k});
    if (LOS_mediator_objects[0]->has_variable(y))
        requests.push_back({y, y_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r1))
        requests.push_back({r1, r1_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r2))
        requests.push_back({r2, r2_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r3))
        requests.push_back({r3, r3_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r4))
        requests.push_back({r4, r4_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r5))
        requests.push_back({r5, r5_ell_k});

    for (auto& [request, data] : requests)
    {
        cout << "Starting request: " << PS_request_to_string(request) << endl;

        //====================================================================//
        cout << "Building sources" << endl;
        
        using bspline  = boost::math::interpolators::cardinal_cubic_b_spline<double>;
        double eta_min = cosm->eta(FH_bessel::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_bessel::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_bessel::keta_chebyshev_power);

        vector<double> letavec;
        vector<vector<double>> j00_vals(lkvec.size()), j10_vals(lkvec.size()), j20_vals(lkvec.size()), j22_vals(lkvec.size());
        
        for (size_t kk=0; kk<lkvec.size(); ++kk)
        {
            LOS_mediator_objects[kk]->build_interps(request);
            
            for (int ee=0; ee<(int)eta_samples.size(); ++ee)
            {
                double etav=eta_samples[ee];
                j00_vals[kk].push_back(LOS_mediator_objects[kk]->get_j00_source(etav));
                j10_vals[kk].push_back(LOS_mediator_objects[kk]->get_j10_source(etav));
                j20_vals[kk].push_back(LOS_mediator_objects[kk]->get_j20_source(etav));
                j22_vals[kk].push_back(LOS_mediator_objects[kk]->get_j22_source(etav));
            }
        }

        vector<bspline> j00_spline, j10_spline, j20_spline, j22_spline;
        vector<double> dumS(lkvec.size());
        
        for (int ee=0; ee<(int)eta_samples.size(); ++ee)
        {
            for (size_t kk=0; kk<lkvec.size(); ++kk) dumS[kk]=j00_vals[kk][ee];
            j00_spline.push_back(bspline(dumS.begin(), dumS.end(), lkvec[0], lkvec[1]-lkvec[0]));

            for (size_t kk=0; kk<lkvec.size(); ++kk) dumS[kk]=j10_vals[kk][ee];
            j10_spline.push_back(bspline(dumS.begin(), dumS.end(), lkvec[0], lkvec[1]-lkvec[0]));

            for (size_t kk=0; kk<lkvec.size(); ++kk) dumS[kk]=j20_vals[kk][ee];
            j20_spline.push_back(bspline(dumS.begin(), dumS.end(), lkvec[0], lkvec[1]-lkvec[0]));

            for (size_t kk=0; kk<lkvec.size(); ++kk) dumS[kk]=j22_vals[kk][ee];
            j22_spline.push_back(bspline(dumS.begin(), dumS.end(), lkvec[0], lkvec[1]-lkvec[0]));
        }

        cout << "Done!" << endl << endl;
        //====================================================================//

        //====================================================================//
        cout << "Performing bessel integral" << endl;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, request, data, k_dense, all_ells, eta_min, eta_max, eta0, eta_samples, j00_spline, j10_spline, j20_spline, j22_spline)
#endif
        for (size_t kk=0; kk<k_dense.size(); ++kk)
        {
            if ((kk+1)%1000 == 0)
                cout << kk+1 << "/" << k_dense.size()+1 << " n_eta = " << eta_samples.size()+1 << endl;

            double kmpc = k_dense[kk], lk=log(kmpc);

            for (int ell : all_ells)
            {
                using int_data = pair<vector<double>&, int&>;
                vector<double> integrand_samples(eta_samples.size());
                int sample_index = 0;
                int_data samples = {integrand_samples, sample_index};

                auto integrand = [](double eta, void* p)->double{ int_data *d = (int_data *)p; return d->first[d->second++]; };

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j00_spline[i](lk)*FH_bessel::j_ell(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j10_spline[i](lk)*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j20_spline[i](lk)*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j22_spline[i](lk)*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

            }
        }
        cout << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects) delete o;
    LOS_mediator_objects.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << endl;

    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);

    string fname{ path + "power_spectra" + params->addname + ".cl" };
    ofstream ofile{ fname.c_str() };
    if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile  << left << setw(14) << setprecision(8) << "#ell" << " ";

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);

    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            string col = PS_request_to_string(requests[i].first) + "_" + PS_request_to_string(requests[j].first);
            ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    }
    ofile << endl;

    for (int ell : all_ells)
        XY_ell_results[0].push_back(ell);

    int file_counter = 0;
    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            file_counter++;

            for (int ell : all_ells)
            {
                vector<double> vals;
                for (size_t kk=0; kk<k_dense.size(); ++kk)
                {
                    double A_zeta = params->SPDE_pars.def_PDE_vars.A0;
                    double nS = params->SPDE_pars.def_PDE_vars.nS;
                    double n_run = params->SPDE_pars.def_PDE_vars.nrun;
                    double k0_Mpc = params->SPDE_pars.def_PDE_vars.k0;
                    double k_k0   = k_dense[kk]/k0_Mpc;
                    double Pk = 2.0*PI*PI*pow(k_dense[kk], -3.0)*A_zeta*pow(k_k0, nS-1.0+0.5*n_run*log(k_k0));

                    vals.push_back(2.0/PI*pow(k_dense[kk], 2.0)*Pk*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }

                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p; return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(params->FH.kmin, params->FH.kmax,
                                                    FH_bessel::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_results[file_counter].push_back(muK2*ell*(ell+1)/2.0/PI*C_TT_ell);
            }
        }
    }

    XY_ell_results = transpose_matrix(XY_ell_results);
    for (const vector<double>& row : XY_ell_results)
    {
        for (const double& val : row)
            ofile << left << setw(14) << setprecision(8) << val << " ";
        ofile << endl;
    }

    ofile.close();
    cout << "Done!" << endl << endl;
}

//======================================================================================================
//
// Power spectrum setup routine with interpolation
//
//======================================================================================================
void FH_power_spectrum_macro_TK(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);

    string label="";
    if(params->FH.delta_e_model!="none") label+="."+params->FH.delta_e_model;

    //========================================================================//
    cout << endl << "Initialising Bessel cache [TK setup]" << endl;
    bessel_cache::get_instance().initialise();
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;
    int source_spl_nk   = 300; // 500
    int source_spl_neta = 500; // 1000
    vector<int> all_ells = FH_bessel::ell_generator();
    vector<double> k_dense = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_bessel::k_chebyshev_power);
    vector<double> lkvec;
    {
        double high = log(*max_element(k_dense.begin(), k_dense.end()));
        double low  = log(*min_element(k_dense.begin(), k_dense.end()));
        double step = (high-low)/(double)source_spl_nk;
        for (int i=0; i<source_spl_nk; ++i) lkvec.push_back(low + (double)i*step);
    }
    sort(lkvec.begin(), lkvec.end());

    unordered_map<int, vector<double>> T_ell_k;
    unordered_map<int, vector<double>> E_ell_k;
    unordered_map<int, vector<double>> mu_ell_k;
    unordered_map<int, vector<double>> y_ell_k;
    unordered_map<int, vector<double>> r1_ell_k;
    unordered_map<int, vector<double>> r2_ell_k;
    unordered_map<int, vector<double>> r3_ell_k;
    unordered_map<int, vector<double>> r4_ell_k;
    unordered_map<int, vector<double>> r5_ell_k;
    for (int ell : all_ells)
    {
        vector<double> nulls(k_dense.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        r1_ell_k[ell] = nulls;
        r2_ell_k[ell] = nulls;
        r3_ell_k[ell] = nulls;
        r4_ell_k[ell] = nulls;
        r5_ell_k[ell] = nulls;
    }
    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << endl;
    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    for (size_t i=0; i<lkvec.size(); i++)
    {
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, exp(lkvec[i]))} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }
    cout << "Done!" << endl << endl;
    //========================================================================//
    
    //========================================================================//
    // adding output of specific redshift info from one one the modes
    //========================================================================//
    vector<FH_Observer*> observers;
    vector<string> custom_outputs;
    observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, custom_outputs});

    //========================================================================//
    cout << "Running solvers" << endl;
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic), \
        shared(cout, params, lkvec, cosm, solvers, LOS_mediator_objects)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << lkvec.size() << endl;

        if (exp(lkvec[i]) < 0.25)
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.zpts);
    }

    for (FH_solver* s : solvers) delete s;
    solvers.clear();
    
    for (auto o : observers) delete o;
    observers.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    if (LOS_mediator_objects[0]->has_variable(T) ) requests.push_back({T , T_ell_k });
    if (LOS_mediator_objects[0]->has_variable(E) ) requests.push_back({E , E_ell_k });
    if (LOS_mediator_objects[0]->has_variable(mu)) requests.push_back({mu, mu_ell_k});
    if (LOS_mediator_objects[0]->has_variable(y) ) requests.push_back({y , y_ell_k });
    if (LOS_mediator_objects[0]->has_variable(r1)) requests.push_back({r1, r1_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r2)) requests.push_back({r2, r2_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r3)) requests.push_back({r3, r3_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r4)) requests.push_back({r4, r4_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r5)) requests.push_back({r5, r5_ell_k});

    for (auto& [request, data] : requests)
    {
        cout << "Starting request: " << PS_request_to_string(request) << endl;

        //====================================================================//
        cout << "Building sources" << endl;
        using bspline  = boost::math::interpolators::cardinal_cubic_b_spline<double>;
        double eta_min = cosm->eta(FH_bessel::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_bessel::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_bessel::keta_chebyshev_power);

        vector<double> letavec;
        vector<vector<double>> j00_vals(lkvec.size()), j10_vals(lkvec.size()), j20_vals(lkvec.size()), j22_vals(lkvec.size());

        for (size_t kk=0; kk<lkvec.size(); ++kk)
        {
            LOS_mediator_objects[kk]->build_interps(request);
            for (int ee=0; ee<source_spl_neta; ++ee)
            {
                double leta = log(eta_min) + (double)ee*(log(eta_max) - log(eta_min))/(double)source_spl_neta;
                letavec.push_back(leta);

                double etav=exp(leta);
                j00_vals[kk].push_back(LOS_mediator_objects[kk]->get_j00_source(etav));
                j10_vals[kk].push_back(LOS_mediator_objects[kk]->get_j10_source(etav));
                j20_vals[kk].push_back(LOS_mediator_objects[kk]->get_j20_source(etav));
                j22_vals[kk].push_back(LOS_mediator_objects[kk]->get_j22_source(etav));
            }
        }

        bspline_2D j00_spline(j00_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j10_spline(j10_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j20_spline(j20_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j22_spline(j22_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        cout << "Done!" << endl << endl;
        //====================================================================//

        //====================================================================//
        cout << "Performing bessel integral" << endl;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, request, data, k_dense, all_ells, eta_min, eta_max, eta0, eta_samples, j00_spline, j10_spline, j20_spline, j22_spline)
#endif
        for (size_t kk=0; kk<k_dense.size(); ++kk)
        {
            if ((kk+1)%1000 == 0)
                cout << kk+1 << "/" << k_dense.size()+1 << " n_eta = " << eta_samples.size()+1 << endl;

            double kmpc = k_dense[kk];

            bspline local_j00_spline = j00_spline.get_spline_at_x(log(kmpc));
            bspline local_j10_spline = j10_spline.get_spline_at_x(log(kmpc));
            bspline local_j20_spline = j20_spline.get_spline_at_x(log(kmpc));
            bspline local_j22_spline = j22_spline.get_spline_at_x(log(kmpc));

            for (int ell : all_ells)
            {
                using int_data = pair<vector<double>&, int&>;
                vector<double> integrand_samples(eta_samples.size());
                int sample_index = 0;
                int_data samples = {integrand_samples, sample_index};

                auto integrand = [](double eta, void* p)->double{ int_data *d = (int_data *)p; return d->first[d->second++]; };

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j00_spline(log(eta_samples[i]))*FH_bessel::j_ell(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j10_spline(log(eta_samples[i]))*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j20_spline(log(eta_samples[i]))*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j22_spline(log(eta_samples[i]))*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

            }
        }
        cout << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects)
        delete o;
    LOS_mediator_objects.clear();
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << endl;

    string fname{ path + "power_spectra" + label + params->addname };
    ofstream ofile{ fname.c_str() };
    if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile  << left << setw(14) << setprecision(8) << "#ell" << " ";

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);

    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            string col = PS_request_to_string(requests[i].first) + "_" + PS_request_to_string(requests[j].first);
            ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    }
    ofile << endl;

    for (int ell : all_ells)
        XY_ell_results[0].push_back(ell);

    int file_counter = 0;
    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            file_counter++;

            for (int ell : all_ells)
            {
                vector<double> vals;
                for (size_t kk=0; kk<k_dense.size(); ++kk)
                {
                    double A_zeta = params->SPDE_pars.def_PDE_vars.A0;
                    double nS     = params->SPDE_pars.def_PDE_vars.nS;
                    double n_run  = params->SPDE_pars.def_PDE_vars.nrun;
                    double k0_Mpc = params->SPDE_pars.def_PDE_vars.k0;
                    double k_k0   = k_dense[kk]/k0_Mpc;
                    double Pk = 2.0*PI*PI*pow(k_dense[kk], -3.0)*A_zeta*pow(k_k0, nS-1.0+0.5*n_run*log(k_k0));

                    //vals.push_back(Pk*pow(theta_ell, 2.0));
                    vals.push_back(2.0/PI*pow(k_dense[kk], 2.0)*Pk*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }

                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p; return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(params->FH.kmin, params->FH.kmax,
                                                    FH_bessel::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_results[file_counter].push_back(muK2*ell*(ell+1)/2.0/PI*C_TT_ell);
            }
        }
    }

    XY_ell_results = transpose_matrix(XY_ell_results);
    for (const vector<double>& row : XY_ell_results)
    {
        for (const double& val : row)
            ofile << left << setw(14) << setprecision(8) << val << " ";
        ofile << endl;
    }

    ofile.close();
    cout << "Done!" << endl << endl;
}

//======================================================================================================
//
// Power spectrum setup routine with interpolation
//
//======================================================================================================
void FH_power_spectrum_macro_TK_mod(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);

    string label="";
    if(params->FH.delta_e_model!="none") label+="."+params->FH.delta_e_model;

    //========================================================================//
    cout << endl << "Initialising Bessel cache [modified TK setup]" << endl;
    
    bessel_cache::get_instance().initialise();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;
    
    int source_spl_nk   = 300; // 500
    int source_spl_neta = 500; // 1000
    vector<int> all_ells = FH_bessel::ell_generator();
    
    vector<double> k_dense = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_bessel::k_chebyshev_power);
    vector<double> lkvec;
    double high = log(*max_element(k_dense.begin(), k_dense.end()));
    double low  = log(*min_element(k_dense.begin(), k_dense.end()));
    double step = (high-low)/(double)source_spl_nk;
    for (int i=0; i<source_spl_nk; ++i) lkvec.push_back(low + (double)i*step);
    sort(lkvec.begin(), lkvec.end());

    unordered_map<int, vector<double>> T_ell_k;
    unordered_map<int, vector<double>> E_ell_k;
    unordered_map<int, vector<double>> mu_ell_k;
    unordered_map<int, vector<double>> y_ell_k;
    unordered_map<int, vector<double>> r1_ell_k;
    unordered_map<int, vector<double>> r2_ell_k;
    unordered_map<int, vector<double>> r3_ell_k;
    unordered_map<int, vector<double>> r4_ell_k;
    unordered_map<int, vector<double>> r5_ell_k;
    
    for (int ell : all_ells)
    {
        vector<double> nulls(k_dense.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        r1_ell_k[ell] = nulls;
        r2_ell_k[ell] = nulls;
        r3_ell_k[ell] = nulls;
        r4_ell_k[ell] = nulls;
        r5_ell_k[ell] = nulls;
    }
    
    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << endl;
    
    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    for (size_t i=0; i<lkvec.size(); i++)
    {
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, exp(lkvec[i]))} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }
    
    cout << "Done!" << endl << endl;
    //========================================================================//
    
    //========================================================================//
    // adding output of specific redshift info from one one the modes
    //========================================================================//
    vector<FH_Observer*> observers;
    vector<string> custom_outputs;
    observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, custom_outputs});

    //========================================================================//
    cout << "Running solvers" << endl;
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic), \
        shared(cout, params, lkvec, cosm, solvers, LOS_mediator_objects)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << lkvec.size() << endl;

        if (exp(lkvec[i]) < 0.25) // TODO: implement better k-dependent zend setup
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.zpts);
    }

    for (FH_solver* s : solvers) delete s;
    solvers.clear();
    
    for (auto o : observers) delete o;
    observers.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    if (LOS_mediator_objects[0]->has_variable(T) ) requests.push_back({T , T_ell_k });
    if (LOS_mediator_objects[0]->has_variable(E) ) requests.push_back({E , E_ell_k });
    if (LOS_mediator_objects[0]->has_variable(mu)) requests.push_back({mu, mu_ell_k});
    if (LOS_mediator_objects[0]->has_variable(y) ) requests.push_back({y , y_ell_k });
    if (LOS_mediator_objects[0]->has_variable(r1)) requests.push_back({r1, r1_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r2)) requests.push_back({r2, r2_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r3)) requests.push_back({r3, r3_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r4)) requests.push_back({r4, r4_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r5)) requests.push_back({r5, r5_ell_k});

    using bspline  = boost::math::interpolators::cardinal_cubic_b_spline<double>;
    double eta_min = cosm->eta(FH_bessel::zmax)/const_Mpc;
    double eta_max = cosm->eta(FH_bessel::zmin)/const_Mpc;
    double eta0    = cosm->eta(0.0)/const_Mpc;
    vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_bessel::keta_chebyshev_power);

    for (auto& [request, data] : requests)
    {
        cout << "Starting request: " << PS_request_to_string(request) << endl << endl;

        //====================================================================//
        cout << "Building sources" << endl;

        vector<double> letavec;
        vector<vector<double>> j00_vals(lkvec.size()), j10_vals(lkvec.size()), j20_vals(lkvec.size()), j22_vals(lkvec.size());

        for (size_t kk=0; kk<lkvec.size(); ++kk)
        {
            LOS_mediator_objects[kk]->build_interps(request);
            
            for (int ee=0; ee<source_spl_neta; ++ee)
            {
                double leta = log(eta_min) + (double)ee*(log(eta_max) - log(eta_min))/(double)source_spl_neta;
                double etav = exp(leta);

                letavec.push_back(leta);
                j00_vals[kk].push_back(LOS_mediator_objects[kk]->get_j00_source(etav));
                j10_vals[kk].push_back(LOS_mediator_objects[kk]->get_j10_source(etav));
                j20_vals[kk].push_back(LOS_mediator_objects[kk]->get_j20_source(etav));
                j22_vals[kk].push_back(LOS_mediator_objects[kk]->get_j22_source(etav));
            }
        }

        bspline_2D j00_spline(j00_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j10_spline(j10_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j20_spline(j20_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j22_spline(j22_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        
        //====================================================================//
        cout << "Performing bessel integral" << endl;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, request, data, k_dense, all_ells, eta_min, eta_max, eta0, eta_samples, j00_spline, j10_spline, j20_spline, j22_spline)
#endif
        for (size_t kk=0; kk<k_dense.size(); ++kk)
        {
            if ((kk+1)%1024 == 0)
                cout << kk+1 << "/" << k_dense.size()+1 << " n_eta = " << eta_samples.size()+1 << endl;

            double kmpc = k_dense[kk];

            bspline local_j00_spline = j00_spline.get_spline_at_x(log(kmpc));
            bspline local_j10_spline = j10_spline.get_spline_at_x(log(kmpc));
            bspline local_j20_spline = j20_spline.get_spline_at_x(log(kmpc));
            bspline local_j22_spline = j22_spline.get_spline_at_x(log(kmpc));

            for (int ell : all_ells)
            {
                using int_data = pair<vector<double>&, int&>;
                vector<double> integrand_samples(eta_samples.size());
                int sample_index = 0;
                int_data samples = {integrand_samples, sample_index};

                auto integrand = [](double eta, void* p)->double{ int_data *d = (int_data *)p; return d->first[d->second++]; };

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j00_spline(log(eta_samples[i]))*FH_bessel::j_ell(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j10_spline(log(eta_samples[i]))*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j20_spline(log(eta_samples[i]))*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j22_spline(log(eta_samples[i]))*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);
            }
        }
        
        cout << "Done with request " << PS_request_to_string(request) << endl << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects)
        delete o;
    LOS_mediator_objects.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << endl;

    string fname{ path + "power_spectra" + label + params->addname };
    ofstream ofile{ fname.c_str() };
    if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile  << left << setw(14) << setprecision(8) << "#ell" << " ";

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);

    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            string col = PS_request_to_string(requests[i].first) + "_" + PS_request_to_string(requests[j].first);
            ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    }
    ofile << endl;

    for (int ell : all_ells)
        XY_ell_results[0].push_back(ell);

    int file_counter = 0;
    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            file_counter++;

            for (int ell : all_ells)
            {
                vector<double> vals;
                
//                ofstream ofile("./test_ell_"+int_to_string(ell)+".dat");
//                ofile.precision(8);
//                cout << " ell = " << ell << endl;
                
                for (size_t kk=0; kk<k_dense.size(); ++kk)
                {
                    double A_zeta = params->SPDE_pars.def_PDE_vars.A0;
                    double nS     = params->SPDE_pars.def_PDE_vars.nS;
                    double n_run  = params->SPDE_pars.def_PDE_vars.nrun;
                    double k0_Mpc = params->SPDE_pars.def_PDE_vars.k0;
                    double k_k0   = k_dense[kk]/k0_Mpc;
                    double Pk = 2.0*PI*PI*pow(k_dense[kk], -3.0)*A_zeta*pow(k_k0, nS-1.0+0.5*n_run*log(k_k0));

                    vals.push_back(2.0/PI*pow(k_dense[kk], 2.0)*Pk*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                    
//                    ofile << k_dense[kk] << " " << vals.back() << endl;
                }

//                ofile.close();
                
                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p; return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(params->FH.kmin, params->FH.kmax,
                                                    FH_bessel::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_results[file_counter].push_back(muK2*ell*(ell+1)/2.0/PI*C_TT_ell);
            }
        }
    }

    XY_ell_results = transpose_matrix(XY_ell_results);
    for (const vector<double>& row : XY_ell_results)
    {
        for (const double& val : row)
            ofile << left << setw(14) << setprecision(8) << val << " ";
        ofile << endl;
    }

    ofile.close();
    
    cout << "Done!" << endl << endl;
}

//======================================================================================================
//
// Power spectrum setup routine with interpolation
//
//======================================================================================================
void FH_power_spectrum_macro_JC(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=params->path+"./FH/";
    create_directory_if_it_does_not_exist(path, 1);

    string label="";
    if(params->FH.delta_e_model!="none") label+="."+params->FH.delta_e_model;

    //========================================================================//
    cout << endl << "Initialising Bessel cache [TK setup]" << endl;
    bessel_cache::get_instance().initialise();
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;
    int source_spl_nk   = 300; // 500
    int source_spl_neta = 500; // 1000
    vector<int> all_ells = FH_bessel::ell_generator();

    //========================================================================//
    // integral setup
    //========================================================================//
    int k_chebyshev_power   = 12; //FH_bessel::k_chebyshev_power;
    vector<double> lk_dense = get_chebyshev_spacing(log(params->FH.kmin), log(params->FH.kmax), k_chebyshev_power);
    
    vector<double> lkvec;
    {
        double high = log(params->FH.kmax);
        double low  = log(params->FH.kmin);
        double step = (high-low)/(double)source_spl_nk;
        for (int i=0; i<source_spl_nk; ++i) lkvec.push_back(low + (double)i*step);
    }
    sort(lkvec.begin(), lkvec.end());

    unordered_map<int, vector<double>> T_ell_k;
    unordered_map<int, vector<double>> E_ell_k;
    unordered_map<int, vector<double>> mu_ell_k;
    unordered_map<int, vector<double>> y_ell_k;
    unordered_map<int, vector<double>> r1_ell_k;
    unordered_map<int, vector<double>> r2_ell_k;
    unordered_map<int, vector<double>> r3_ell_k;
    unordered_map<int, vector<double>> r4_ell_k;
    unordered_map<int, vector<double>> r5_ell_k;
    for (int ell : all_ells)
    {
        vector<double> nulls(lk_dense.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        r1_ell_k[ell] = nulls;
        r2_ell_k[ell] = nulls;
        r3_ell_k[ell] = nulls;
        r4_ell_k[ell] = nulls;
        r5_ell_k[ell] = nulls;
    }
    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << endl;
    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    for (size_t i=0; i<lkvec.size(); i++)
    {
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, exp(lkvec[i]))} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }
    cout << "Done!" << endl << endl;
    //========================================================================//
    
    //========================================================================//
    // adding output of specific redshift info from one one the modes
    //========================================================================//
    vector<FH_Observer*> observers;
    vector<string> custom_outputs;
    observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, custom_outputs});

    //========================================================================//
    cout << "Running solvers" << endl;
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic), \
        shared(cout, params, lkvec, cosm, solvers, LOS_mediator_objects)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << lkvec.size() << endl;

        if (exp(lkvec[i]) < 0.25)
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.zpts);
    }

    for (FH_solver* s : solvers) delete s;
    solvers.clear();
    
    for (auto o : observers) delete o;
    observers.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    if (LOS_mediator_objects[0]->has_variable(T) ) requests.push_back({T , T_ell_k });
    if (LOS_mediator_objects[0]->has_variable(E) ) requests.push_back({E , E_ell_k });
    if (LOS_mediator_objects[0]->has_variable(mu)) requests.push_back({mu, mu_ell_k});
    if (LOS_mediator_objects[0]->has_variable(y) ) requests.push_back({y , y_ell_k });
    if (LOS_mediator_objects[0]->has_variable(r1)) requests.push_back({r1, r1_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r2)) requests.push_back({r2, r2_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r3)) requests.push_back({r3, r3_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r4)) requests.push_back({r4, r4_ell_k});
    if (LOS_mediator_objects[0]->has_variable(r5)) requests.push_back({r5, r5_ell_k});

    for (auto& [request, data] : requests)
    {
        cout << "Starting request: " << PS_request_to_string(request) << endl;

        //====================================================================//
        cout << "Building sources" << endl;
        using bspline  = boost::math::interpolators::cardinal_cubic_b_spline<double>;
        double eta_min = cosm->eta(FH_bessel::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_bessel::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_bessel::keta_chebyshev_power);

        vector<double> letavec;
        vector<vector<double>> j00_vals(lkvec.size()), j10_vals(lkvec.size()), j20_vals(lkvec.size()), j22_vals(lkvec.size());

        for (size_t kk=0; kk<lkvec.size(); ++kk)
        {
            LOS_mediator_objects[kk]->build_interps(request);
            for (int ee=0; ee<source_spl_neta; ++ee)
            {
                double leta = log(eta_min) + (double)ee*(log(eta_max) - log(eta_min))/(double)source_spl_neta;
                letavec.push_back(leta);

                double etav=exp(leta);
                j00_vals[kk].push_back(LOS_mediator_objects[kk]->get_j00_source(etav));
                j10_vals[kk].push_back(LOS_mediator_objects[kk]->get_j10_source(etav));
                j20_vals[kk].push_back(LOS_mediator_objects[kk]->get_j20_source(etav));
                j22_vals[kk].push_back(LOS_mediator_objects[kk]->get_j22_source(etav));
            }
        }

        bspline_2D j00_spline(j00_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j10_spline(j10_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j20_spline(j20_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        bspline_2D j22_spline(j22_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
        
        cout << "Done!" << endl << endl;
        //====================================================================//

        //====================================================================//
        cout << "Performing bessel integral (over eta)" << endl;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, request, data, lk_dense, all_ells, eta_min, eta_max, eta0, eta_samples, j00_spline, j10_spline, j20_spline, j22_spline)
#endif
        for (size_t kk=0; kk<lk_dense.size(); ++kk)
        {
            if ((kk+1)%1000 == 0)
                cout << kk+1 << "/" << lk_dense.size()+1 << " n_eta = " << eta_samples.size()+1 << endl;

            double lkmpc = lk_dense[kk], kmpc=exp(lkmpc);

            bspline local_j00_spline = j00_spline.get_spline_at_x(lkmpc);
            bspline local_j10_spline = j10_spline.get_spline_at_x(lkmpc);
            bspline local_j20_spline = j20_spline.get_spline_at_x(lkmpc);
            bspline local_j22_spline = j22_spline.get_spline_at_x(lkmpc);

            for (int ell : all_ells)
            {
                using int_data = pair<vector<double>&, int&>;
                vector<double> integrand_samples(eta_samples.size());
                int sample_index = 0;
                int_data samples = {integrand_samples, sample_index};

                auto integrand = [](double eta, void* p)->double{ int_data *d = (int_data *)p; return d->first[d->second++]; };

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j00_spline(log(eta_samples[i]))*FH_bessel::j_ell(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j10_spline(log(eta_samples[i]))*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j20_spline(log(eta_samples[i]))*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j22_spline(log(eta_samples[i]))*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_bessel::keta_chebyshev_power, integrand, &samples, 1,  0);

            }
        }
        cout << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects)
        delete o;
    LOS_mediator_objects.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << endl;

    string fname{ path + "power_spectra" + label + params->addname };
    ofstream ofile{ fname.c_str() };
    if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile  << left << setw(14) << setprecision(8) << "#ell" << " ";

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);

    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            string col = PS_request_to_string(requests[i].first) + "_" + PS_request_to_string(requests[j].first);
            ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    }
    ofile << endl;

    for (int ell : all_ells)
        XY_ell_results[0].push_back(ell);

    int file_counter = 0;
    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            file_counter++;

            for (int ell : all_ells)
            {
                vector<double> vals;
                for (size_t kk=0; kk<lk_dense.size(); ++kk)
                {
                    double kmpc   = exp(lk_dense[kk]);
                    double A_zeta = params->SPDE_pars.def_PDE_vars.A0;
                    double nS     = params->SPDE_pars.def_PDE_vars.nS;
                    double n_run  = params->SPDE_pars.def_PDE_vars.nrun;
                    double k0_Mpc = params->SPDE_pars.def_PDE_vars.k0;
                    double k_k0   = kmpc/k0_Mpc;
                    double Pk = 2.0*PI*PI*pow(kmpc, -3.0)*A_zeta*pow(k_k0, nS-1.0+0.5*n_run*log(k_k0));

                    // extra factor of k for dlnk
                    vals.push_back(2.0/PI*pow(kmpc, 3.0)*Pk*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }

                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p; return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(log(params->FH.kmin), log(params->FH.kmax),
                                                    k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_results[file_counter].push_back(muK2*ell*(ell+1)/2.0/PI*C_TT_ell);
            }
        }
    }

    XY_ell_results = transpose_matrix(XY_ell_results);
    for (const vector<double>& row : XY_ell_results)
    {
        for (const double& val : row)
            ofile << left << setw(14) << setprecision(8) << val << " ";
        ofile << endl;
    }

    ofile.close();
    cout << "Done!" << endl << endl;
}
