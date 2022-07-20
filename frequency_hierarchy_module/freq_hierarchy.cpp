//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <iomanip>
#include <algorithm>
#include <utility>
#ifdef OPENMP_ACTIVATED
#include <omp.h>
#endif

#include <boost/math/special_functions/bessel.hpp>

#include "freq_hierarchy.hpp"
#include "spectral_shapes.hpp"
#include "routines.h"
#include "Integration_routines.h"

//============================================================================//
// convert computational variables (Theta, y0, y1, ..., yN, mu) to
// residual distortion parameters (rmax=5) [JC, 20.07.2022]
//============================================================================//
rdistortion_converter::rdistortion_converter()
{
    Nmax=15;
    yi2ri_matrix=FH_read_matrix("frequency_hierarchy_module/matrices/Rotation_yi2ri_30_1000_1GHz.dat");
}

vector<double> rdistortion_converter::convert(const vector<double> &yi)
{
    vector<double> Tyimu(3+Nmax, 0.0);

    // copy all entries of T, y0, y1, ..., yN, mu to full vector
    for(int k=0; k<(int)yi.size()-1; k++) Tyimu[k]=yi[k];
    Tyimu.back()=yi.back();

    return M_dot_V(yi2ri_matrix, Tyimu); // T, y, r1, r2, ..., r5, mu
}

//============================================================================//
// Helper functions
//============================================================================//
double get_x_crit(double z, double theta_cmb)
{
    //if (z<2.0e5) return 0.0;

    double x_dc_0 = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5);
    double x_dc = x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*theta_cmb), 0.5);
    double x_br = 1.23e-3*pow((1.0+z)/2.0e+6, -0.672);

    return pow(pow(x_dc, 2.0)+pow(x_br, 2.0), 0.5);
}

double kD_Mpc_from_z(double z)
{
    return 4.0e-6*pow(1.0+z, 3.0/2.0);
}

double z_from_kD_Mpc(double kD_Mpc)
{
    return pow(kD_Mpc/4.0e-6, 2.0/3.0);
}

pair<double, double> full_aniso_z_range(double k_Mpc, Cosmos* cosm_ptr)
{
    double H0_Mpc = cosm_ptr->Get_H0()*const_Mpc/const_cl;
    double Om_m = cosm_ptr->Get_O_m();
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

    vector<double> rval(mat.size());
    for (size_t i{0}; i<mat.size(); ++i)
    {
        rval[i] = 0.0;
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
            os << left << setw(14) << setprecision(5) << mat[i][j];

        if (i == 0) os << "\\ ";
        else if (i+1 == mat.size()) os << "/ ";
        else os << " |";

        if (i+1!=mat.size()) os << endl;
    }
    return os;
}

ostream& operator<<(ostream& os, const vector<double>& vec)
{
    for (size_t i{0}; i<vec.size(); ++i)
    {
        if (i==0) os << "( ";
        os << left << setw(14) << setprecision(5) << vec[i];
        if (i+1==vec.size()) os << " )";
    }
    return os;
}

//============================================================================//
// Bessel equations
//============================================================================//
double FH_j_ell(int ell, double k_delta_eta)
{
    return boost::math::sph_bessel(ell, k_delta_eta);
}

double FH_j_ell_10(int ell, double k_delta_eta)
{
    return -boost::math::sph_bessel(ell+1, k_delta_eta) + (double)ell/k_delta_eta*boost::math::sph_bessel(ell, k_delta_eta);
}

double FH_j_ell_20(int ell, double k_delta_eta)
{
    return boost::math::sph_bessel(ell+2, k_delta_eta)
                        -(2.0+ell)/k_delta_eta*boost::math::sph_bessel(ell+1, k_delta_eta)
                        +pow((double)ell/k_delta_eta, 2.0)*boost::math::sph_bessel(ell, k_delta_eta);
}

//============================================================================//
// Freq_solver class
//============================================================================//
// ODE definition //
void Freq_solver::set_ode_def(FH_ODE_def* new_ode_def)
{
    delete ode_def;
    ode_def = new_ode_def;
}

// Run solver //
void Freq_solver::solve_system(const double& z_start, const double& z_end, const int& zpts)
{
    //========================================================================//
    // Solver memory
    //========================================================================//
    ODE_solver::ODE_Solver_data ODE_Solver_info;
    ODE_Solver_info.p = ode_def;

    //========================================================================//
    // Loop variables
    //========================================================================//
    double dz_min_fac{ 1.0e-6 };
    double dz_max_fac{ 1.0 };
    int maxorder{ 6 };

    ode_def->_state.z = z_start;

    vector<double> z_vals;
    init_xarr(z_start, z_end, z_vals, zpts, 1, 0);

    //========================================================================//
    // Initialise perturbation
    //========================================================================//
    ODE_Solver_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(ode_def->_state, ode_def->tolerance,
                                          ODE_Solver_info,
                                          [](int* neq, double* z, double* y, double* f, int col, void* p)
                                            { ((FH_ODE_def*) p)->def_ODE(*neq, *z, y, f, col); },
                                          ode_def->num_jac);  // 1 == numerical jacobian

    //========================================================================//
    // Main loop
    //========================================================================//
    notify(solver_start);
    for (int i{1}; i<zpts; ++i){
        ODE_Solver_Solve_history_PDE_ODE_OAE(z_vals[i-1], z_vals[i],
                                             dz_min_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             dz_max_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             ode_def->_state, ODE_Solver_info,
                                             ode_def->number_eqs, 0, maxorder);

        //ODE_Solver_info.Jacobian_ptr->show_whole_matrix();
        notify(solver_step);
    }
    notify(solver_finished);

    // Clear memory and free structures
    ODE_Solver_info.clear();
    z_vals.clear();

    return;
}

//============================================================================//
// LOS integrator
//============================================================================//
FH_LOS_integrator::FH_LOS_integrator(vector<double> k_in, vector<double> z_in, vector<vector<bessel_moment>> grid_in, Cosmos* cosm_in):
kvals{k_in}, zvals{z_in}, k_z_grid{grid_in}, cosm{cosm_in}
{}

FH_LOS_integrator::~FH_LOS_integrator()
{
    kvals.clear();
    zvals.clear();
    k_z_grid.clear();
}

double FH_LOS_integrator::j_ell(int ell, double k_delta_eta)
{
    return boost::math::sph_bessel(ell, k_delta_eta);
}

double FH_LOS_integrator::j_ell_10(int ell, double k_delta_eta)
{
    return -boost::math::sph_bessel(ell+1, k_delta_eta) + (double)ell/k_delta_eta*boost::math::sph_bessel(ell, k_delta_eta);
}

double FH_LOS_integrator::j_ell_20(int ell, double k_delta_eta)
{
    return boost::math::sph_bessel(ell+2, k_delta_eta)
                        -(2.0+ell)/k_delta_eta*boost::math::sph_bessel(ell+1, k_delta_eta)
                        +pow((double)ell/k_delta_eta, 2.0)*boost::math::sph_bessel(ell, k_delta_eta);
}

double FH_LOS_integrator::choose_zmin(int ell, double k)
{
    double rval = zvals[zvals.size()-1];
    return rval;
}

double FH_LOS_integrator::choose_zmax(int ell, double k)
{
    double rval = zvals[0];
    return rval;
}

void FH_LOS_integrator::integrate(int ell_min, int ell_max)
{
    for (int ell = ell_min; ell<=ell_max; ++ell)
        integrate(ell);
}

void FH_LOS_integrator::integrate(int ell)
{
    auto cast_integrand = [](double lx, void* pars){ FH_LOS_integrator *d = (FH_LOS_integrator *)pars; return d->integrand(exp(lx)); };
    vector<double> k_results;

    for (int k_ind = 0; k_ind < (int)kvals.size(); ++k_ind)
    {
        double k = kvals[k_ind];
        vector<double> bessel_1, bessel_2, bessel_3, bessel_4;
        for (const auto& moments : k_z_grid[k_ind])
        {
            bessel_1.push_back(get<0>(moments));
            bessel_2.push_back(get<1>(moments));
            bessel_3.push_back(get<2>(moments));
            bessel_4.push_back(get<3>(moments));
        }
        gsl_loglin_interp_1d interp_1(reverse(zvals), reverse(bessel_1));
        gsl_loglin_interp_1d interp_2(reverse(zvals), reverse(bessel_2));
        gsl_loglin_interp_1d interp_3(reverse(zvals), reverse(bessel_3));

        double rval = 0.0;

        double lzmin = log(choose_zmin(ell, k));
        double lzmax = log(choose_zmax(ell, k));

        //double lzmin = log(zvals[zvals.size()-1]), lzmax = log(zvals[0]);
        double etaf = cosm->eta(0.0)/const_Mpc;

        integrand = [&](double z) -> double { return -z*cosm->g_visi(z)*interp_1.evaluate(z)*j_ell(ell, k*(etaf-cosm->eta(z)/const_Mpc)); };
        //rval += Integrate_using_Patterson_adaptive(lzmin, lzmax, 1.0e-4, 1.0e-20, cast_integrand, this);
        rval += chebyshev_in_regs(lzmin, lzmax, 10, cast_integrand, this, 1,  1);

        integrand = [&](double z) -> double { return -z*cosm->g_visi(z)*interp_2.evaluate(z)*j_ell_10(ell, k*(etaf-cosm->eta(z)/const_Mpc)); };
        //rval += Integrate_using_Patterson_adaptive(lzmin, lzmax, 1.0e-4, 1.0e-20, cast_integrand, this);
        rval += chebyshev_in_regs(lzmin, lzmax, 10, cast_integrand, this, 1,  1);

        integrand = [&](double z) -> double { return -z*cosm->g_visi(z)*interp_3.evaluate(z)*j_ell_20(ell, k*(etaf-cosm->eta(z)/const_Mpc)); };
        //rval += Integrate_using_Patterson_adaptive(lzmin, lzmax, 1.0e-4, 1.0e-20, cast_integrand, this);
        rval += chebyshev_in_regs(lzmin, lzmax, 10, cast_integrand, this, 1,  1);

        k_results.push_back(rval);
    }

    double lkmin = log(kvals[0]), lkmax = log(kvals[kvals.size()-1]);
    gsl_loglin_interp_1d interp(kvals, k_results);
    integrand = [&](double k) -> double { return pow(k, 3.0)*pow(interp.evaluate(k), 2.0); };
    double rval = Integrate_using_Patterson_adaptive(lkmin, lkmax, 1.0e-4, 1.0e-20, cast_integrand, this);
    //double rval = chebyshev_in_regs(lkmin, lkmax, 6, cast_integrand, this, 1,  1);

    //final_values[ell] = 2.0/PI*rval;
    final_values[ell] = (double)(ell*(ell+1))*rval;
    cout << ell << ": " << final_values[ell] << endl;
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

FH_ODE_def* create_ode_def(Parameters_from_initfile* params, Cosmos* cosm)
{
    return create_ode_def(params, cosm, params->FH.ksing);
}

FH_ODE_def* create_ode_def(Parameters_from_initfile* params, Cosmos* cosm, double k_in)
{
    if (params->FH.ode_def == "yn_system")
        return new yn_system{cosm, params->FH.yn_max, create_heating_function(params, cosm)};

    if (params->FH.ode_def == "mu_aniso_system")
    {
        mu_aniso_system* rval = new mu_aniso_system{cosm, k_in,
                                                    params->FH.ell_max_neutrino, params->FH.ell_max_theta,
                                                    params->FH.ell_max_mu};

        rval->set_heating(create_heating_function(params, cosm));
        rval->set_adiabatic(params->FH.zs);
        return rval;
    }

    if (params->FH.ode_def == "yn_aniso_system")
    {
        // Cosmos* cosm_ptr, double k_in, int n_nu_in, int n_yn_in, int n_mu_in, int n_th_in, int yn_max_in
        yn_aniso_system* rval = new yn_aniso_system{cosm, k_in,
                                                    params->FH.ell_max_neutrino, params->FH.ell_max_yn,
                                                    params->FH.ell_max_mu, params->FH.ell_max_theta,
                                                    params->FH.yn_max,
                                                    params->FH.perturbed_heating,
                                                    params->FH.perturbed_therm_em,
                                                    params->FH.perturbed_therm_sc};

        rval->set_heating(create_heating_function(params, cosm));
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
    Freq_solver* solver = new Freq_solver{ create_ode_def(params, cosm) };

    // Pointer needed to keep observers in this scope
    vector<FH_Observer*> observers;

    if (params->FH.screen_print)
        observers.push_back(new FH_screen_update{solver});

    //if (params->FH.state_file)
    //    observers.push_back(new FH_state_file{solver, params->path + params->addname + "_state.dat"});
    
    if (params->FH.spectrum_file)
        observers.push_back(new FH_state_spectrum_observer{solver, params->path + params->addname});

    if (params->FH.state_file)
        observers.push_back(new FH_custom_output{solver, params->path + "custom" + params->addname});

    //observers.push_back( new FH_late_time_integrator(cosm, params->FH.ksing, solver, 2.0e3, 1.0e1) );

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

    vector<Freq_solver*> solvers;
    vector<FH_custom_output*> observers;

    for (int i=0; i<params->FH.kpts; ++i)
    {
        solvers.push_back(new Freq_solver{create_ode_def(params, cosm, kvec[i])});

        if (params->FH.state_file)
        {
            string fname=params->path + "custom_" + int_to_string(i, 4) + params->addname;
            observers.push_back(new FH_custom_output{solvers[i], fname});
        }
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

    string fname=params->path + "custom_all_final" + params->addname;
    ofstream ofile(fname.c_str());
    ofile.precision(6);

    for (int i=0; i<(int)kvec.size(); i++)
    {
        ofile << kvec[i] << " ";

        for(int k=1; k<(int)observers[i]->Get_last_observation().size(); k++)
            ofile << observers[i]->Get_last_observation()[k] << " ";

        ofile << endl;
    }
    ofile.close();

    kvec.clear();

    for (auto s : solvers)
        delete s;
    solvers.clear();

    for (auto o : observers)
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

    {
        // Output dictionary with k values
        string fname{ params->path + "attr_dict.dat" };
        ofstream ofile{ fname.c_str() };
        if(!ofile) throw_error("FH_batch_macro", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << "ODE: " << params->FH.ode_def << "," << endl;
        ofile << "Heating: " << params->FH.heating_mode << "," << endl;

        ofile << "Drho_rho: " << params->FH.Drho_rho << "," << endl;
        ofile << "z_heat: " << params->FH.z_heat << "," << endl;
        ofile << "relative_width_heat: " << params->FH.relative_width_heat << "," << endl;

        ofile << "fdm: " << params->FH.fdm << "," << endl;
        ofile << "Gamma_X: " << params->FH.Gamma_X << "," << endl;

        ofile << "ell_max_neutrino: " << params->FH.ell_max_neutrino << "," << endl;
        ofile << "ell_max_theta: " << params->FH.ell_max_theta << "," << endl;
        ofile << "ell_max_mu: " << params->FH.ell_max_mu << "," << endl;

        vector<double> zvals;
        init_xarr(params->FH.zs, params->FH.ze, zvals, params->FH.zpts, 1, 0);
        ofile << "z: [";
        for (int i{0}; i<params->FH.zpts; ++i)
        {
            if (i != 0)
                ofile << ", ";
            ofile << zvals[i];
        }
        ofile << "]," << endl;

        for (int i{0}; i<params->FH.kpts; ++i)
            ofile << i << ": " << kvec[i] << "," << endl;

        ofile.close();
    }

    vector<Freq_solver*> solvers;
    vector<FH_Observer*> observers;

    for (int i{}; i<params->FH.kpts; ++i)
    {
        solvers.push_back(new Freq_solver{create_ode_def(params, cosm, kvec[i])});

        if (params->FH.state_file)
            observers.push_back(new FH_state_file{solvers[i], params->path + params->addname + "_state_" + to_string(i) + ".dat"});

        if (params->FH.spectrum_file)
            observers.push_back(new FH_state_spectrum_observer{solvers[i], params->path + params->addname});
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
    FH_finalstate_file* final_state_recorder = (params->FH.state_file) ? new FH_finalstate_file{params->path + params->addname + "_branching.dat"} : nullptr;
    FH_finalstate_spectrum* final_state_freq_recorder = (params->FH.spectrum_file) ? new FH_finalstate_spectrum{params->path + params->addname + "_greens.dat"} : nullptr;

    size_t pts { 128 };
    vector<double> gauss_means(pts);
    init_xarr(1e7, 2e3, &gauss_means[0], pts, 1, 0);

    vector<Freq_solver*> solvers;
    for (size_t i{0}; i<pts; ++i)
    {
        params->FH.z_heat = gauss_means[i];
        solvers.push_back( new Freq_solver{ create_ode_def(params, cosm) } );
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
                                 gauss_means[i]*(1.0-6.0*params->FH.relative_width_heat), 5000);
        solvers[i]->solve_system(gauss_means[i]*(1.0-6.0*params->FH.relative_width_heat), 250, 1000);
    }

    // Comment JC: I do not think you need to delete each. Clear does the job
    for (size_t i{0}; i<pts; ++i) delete solvers[i];
    solvers.clear();

    delete final_state_recorder;
    delete final_state_freq_recorder;
}

void FH_LOS_macro(Parameters_from_initfile* params, Cosmos* cosm)
{
    // Even spacing in logk space
    vector<double> kvec(params->FH.kpts);
    init_xarr(params->FH.kmin, params->FH.kmax, &kvec[0], params->FH.kpts, 1, 0);

    vector<Freq_solver*> solvers;
    vector<FH_late_time_integrator*> late_time_integrators;
    //FH_LOS_observer los_obj(1.0e4, 1.0e1);
    for (int i{}; i<params->FH.kpts; ++i)
    {
        solvers.push_back(new Freq_solver{create_ode_def(params, cosm, kvec[i])});
        late_time_integrators.push_back( new FH_late_time_integrator(cosm, kvec[i], solvers[i], 2.0e3, 1.1e2) );
        //los_obj.add_subject(solvers[i], kvec[i]);
    }

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), shared(cout, params, kvec, solvers)
#endif
    for (int i=0; i<(int)kvec.size(); i++)
    {
        if ((i+1)%100 == 0)
            cout << i+1 << "/" << kvec.size() << endl;

        solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);

        delete solvers[i];
    }

    //kvec.clear();
    solvers.clear();

    for (int ell=1; ell<=2000; ell++)
    {
        vector<double> vals;
        for (int i=0; i<(int)kvec.size(); i++)
            vals.push_back(pow(late_time_integrators[i]->results.at(ell), 2.0));

        gsl_loglin_interp_1d interp(kvec, vals);
        auto integrand = [](double lk, void* p)->double{ gsl_loglin_interp_1d *d = (gsl_loglin_interp_1d *)p; return 2.0/PI*pow(exp(lk),3.0)*d->evaluate(exp(lk)); };
        double C_TT_ell = chebyshev_in_regs(log(params->FH.kmin), log(params->FH.kmax), 10, integrand, &interp, 1, 1);
        cout << ell << ": " << C_TT_ell << endl;
    }

}
