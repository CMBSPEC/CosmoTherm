//==============================================================================
// Author: Tom Kite (Sept 2021)
// Last modification: Sept 2021
// University of Manchester
// All rights reserved.
//==============================================================================

#include <iostream>
#include <string>
#include <fstream>

#ifdef OPENMP_ACTIVATED
#include <omp.h>
#endif

#include "T2_approx.h"
#include "Integration_routines.h"

//============================================================================//
//============================== T2_approx Class =============================//
//============================================================================//
T2_approx::T2_approx()
{
    allocate_splines();
}

T2_approx::T2_approx(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in)
{
    allocate_splines();
    init(params_in, cosm_ptr_in);
}

void T2_approx::init(Parameters_from_initfile *params_in, Cosmos *cosm_ptr_in)
{
    cosm_ptr = cosm_ptr_in;
    params = params_in;
    P_zeta.set_power_spectrum(params);
    init_splines();
    aniso_solver = new Anisotropies;
    aniso_solver->init(params, cosm_ptr);

    nu_kD = true;
}

void T2_approx::init_splines()
{
    allocate_splines();

    // setup splines for eta and kD
    int n_spline = 5000;
    vector<double> log_a(n_spline);
    vector<double> log_eta(n_spline);
    vector<double> log_kD(n_spline);
    vector<double> log_rs(n_spline);

    init_xarr(log(1.0e-10), log(1.0), &log_a[0], n_spline, 0, 0);

    for(int i=0; i<n_spline; i++)
    {
        double z = 1.0/exp(log_a[i]) - 1.0;
        log_eta[i] = log(cosm_ptr->eta(z)/const_Mpc);
        log_kD[i] = log(cosm_ptr->k_D(z)*const_Mpc);
        log_rs[i] = log(cosm_ptr->r_s(z)/const_Mpc);
    }

    update_spline_coeffies_JC(mem_index_eta, n_spline, &log_a[0], &log_eta[0], "T2_approx::eta");
    update_spline_coeffies_JC(mem_index_kD, n_spline, &log_a[0], &log_kD[0], "T2_approx::kD");
    update_spline_coeffies_JC(mem_index_rs, n_spline, &log_a[0], &log_rs[0], "T2_approx::rs");


    log_a.clear();
    log_eta.clear();
    log_kD.clear();
}

void T2_approx::allocate_splines()
{
    if (mem_index_eta == -1)
        mem_index_eta = set_trivial_spline("T2_approx::eta");
    if (mem_index_kD == -1)
        mem_index_kD = set_trivial_spline("T2_approx::kD");
    if (mem_index_rs == -1)
        mem_index_rs = set_trivial_spline("T2_approx::rs");
}

T2_approx::~T2_approx()
{
    if (mem_index_eta != -1)
        free_spline_JC(mem_index_eta);
    if (mem_index_kD != -1)
        free_spline_JC(mem_index_kD);
    if (mem_index_rs != -1)
        free_spline_JC(mem_index_rs);

    delete aniso_solver;
}

//============================================================================//
// Spline accessors
double T2_approx::eta_spl(double z)
{
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_eta));
}

double T2_approx::kD_spl(double z)
{
    if (nu_kD && z > 8.7e+6)
        return 1.0e+5;
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_kD));
}

double T2_approx::rs_spl(double z)
{
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_rs));
}

//============================================================================//
// Base quantities
double T2_approx::J_bb(double z)
{
    return exp(-pow(z/2.0e+6, 2.5));
}

double T2_approx::G_T(double z)
{
    return (3.0-J_bb(z))/4.0;
}

double T2_approx::kD_to_z_approx(double kD)
{
    return pow(kD/4.0e-6, 2.0/3.0) - 1.0;
}

double T2_approx::theta_2(double k, double z)
{
    double f_nu_0 = (cosm_ptr->Get_O_rel()-cosm_ptr->Get_O_g())/cosm_ptr->Get_O_rel();
    double D = 1.0/(1.0+4.0/15.0*f_nu_0);
    //double rs = eta_spl(z)/pow(3.0, 0.5);
    double rs = rs_spl(z);
    return 8.0/15.0*(1.0+z)*k*D*const_cl/const_Mpc/cosm_ptr->dtau_C_dz(z)/cosm_ptr->dz_dt(z)/pow(3.0, 0.5)*sin(k*rs)*exp(-pow(k/kD_spl(z), 2.0));
}

//============================================================================//
// Approximate integrated quantities
double T2_approx::window_T_approx(double k1, double k2, double z, double zmax)
{
    int_var.k1 = k1;
    int_var.k2 = k2;

    auto integrand = [](double logz, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double z = exp(logz);
        double k1 = obj->int_var.k1;
        double k2 = obj->int_var.k2;

        double fac = -15.0*obj->cosm_ptr->dtau_C_dz(z);

        return fac*obj->G_T(z)*obj->theta_2(k1, z)*obj->theta_2(k2, z)*z;
    };

    vector<double> z_regs(n_z_regs);
    init_xarr(z, zmax, &z_regs[0], n_z_regs, 1, 0);

    double rval = 0.0;
    double epsrel = 1.0e-5;
    double epsabs = 1.0e-20;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
        shared(cout, z_regs, rval, epsabs, epsrel, integrand)
#endif
    for (size_t i=1; i<z_regs.size(); i++)
    {
        double tmp =  Integrate_using_Patterson_adaptive(log(z_regs[i-1]), log(z_regs[i]),
                                                         epsrel, epsabs,
                                                         integrand, this);
        #ifdef OPENMP_ACTIVATED
        #pragma omp critical
        #endif
        {
            rval += tmp;
        }
    }

    z_regs.clear();
    return rval;
}

//============================================================================//
// Full integrated quantities
vector<double> T2_approx::window_T_full(double k1, double k2, vector<double> zs, double zmax)
{
    auto z1_range = full_aniso_z_range(k1, cosm_ptr, params);
    auto z2_range = full_aniso_z_range(k2, cosm_ptr, params);
    double z1s = get<0>(z1_range);
    double z1e = get<1>(z1_range);
    double z2s = get<0>(z2_range);
    double z2e = get<1>(z2_range);

    vector<double> zvec(params->zpts);
    vector<Aniso_solution_data> sol_data_k1;
    vector<Aniso_solution_data> sol_data_k2;
    vector<double> theta_2_k1;
    vector<double> theta_2_k2;
    init_xarr(max(z1s, z2s), min(z1e, z2e), &zvec[0], params->zpts, 1, 0);

    aniso_solver->set_k(k1);
    aniso_solver->solve_anisotropy(zvec, &sol_data_k1);

    if (k2 != k1)
    {
        aniso_solver->set_k(k2);
        aniso_solver->solve_anisotropy(zvec, &sol_data_k2);
    }
    else
    {
        sol_data_k2 = sol_data_k1;
    }

    for (int i=0; i<params->zpts; i++)
    {
        theta_2_k1.push_back(sol_data_k1[i].get_Theta(2));
        theta_2_k2.push_back(sol_data_k2[i].get_Theta(2));
    }

    sol_data_k1.clear();
    sol_data_k2.clear();

    vector<double> rval(zs.size());
    for (size_t i=0; i<zs.size(); i++)
    {
        rval[i] = 0.0;
        for (int j=0; j<params->zpts-1; j++)
        {
            if (zvec[j+1] > zmax)
                continue;
            if (zvec[j] < zs[i])
                break;
            double fac = -15.0*cosm_ptr->dtau_C_dz(zvec[j])*G_T(zvec[j]);
            double transfers = (theta_2_k1[j]*theta_2_k2[j]+theta_2_k1[j+1]*theta_2_k2[j+1])/2.0;
            double delta = zvec[j]-zvec[j+1];
            rval[i] += fac*transfers*delta;
        }
    }

    zvec.clear();
    theta_2_k1.clear();
    theta_2_k2.clear();
    return rval;
}

vector<vector<double>> T2_approx::window_T_full_parallel(vector<double> kvec, vector<double> zs, double zmax)
{
    vector<vector<double>> rval(kvec.size());

    T2_approx* solvers = new T2_approx[omp_get_max_threads()];
    for (int i=0; i<omp_get_max_threads(); i++)
        solvers[i].init(params, cosm_ptr);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(guided) \
        shared(cout, solvers, rval, kvec, zs, zmax)
#endif
    for (size_t i=0; i<kvec.size(); i++)
    {
        rval[i] = solvers[omp_get_thread_num()].window_T_full(kvec[i], kvec[i], zs, zmax);
    }
    delete[] solvers;
    return rval;
}


//============================================================================//
// Output functions
void T2_approx::debug_output(string name)
{
    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::debug_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->zpts;
    double k_eval = params->kmin;
    vector<double> zvec(n_eval);
    init_xarr(1.0e8, 1.0e4, &zvec[0], n_eval, 1, 0);

    ofile << "# z"
          << " " << "\\eta\\,\\,[{\\rm\\,Mpc}]"
          << " " << "k_D\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " " << "J_{bb\\rm}"
          << " " << "G_T"
          << " " << "\\mathcal{T}_2"
          << endl;
    for (size_t i=0; i<n_eval; i++)
    {
        double z_eval = zvec[i];
        ofile << z_eval
              << " " << eta_spl(z_eval)
              << " " << kD_spl(z_eval)
              << " " << J_bb(z_eval)
              << " " << G_T(z_eval)
              << " " << theta_2(k_eval, z_eval)
              << endl;
    }

    ofile.close();
    return;
}

void T2_approx::window_samek_approx_output(string name)
{
    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::window_samek_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->kpts;
    vector<double> kvec(n_eval);
    init_xarr(params->kmin, params->kmax, &kvec[0], n_eval, 1, 0);

    ofile << "# k\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " " << "W_{T,\\,{\\rm\\,No\\,}\\nu}^{z_=10^3}"
          << " " << "W_{T,\\,{\\rm\\,No\\,}\\nu}^{z_=10^4}"
          << " " << "W_{T,\\,{\\rm\\,No\\,}\\nu}^{z_=10^5}"
          << " " << "W_{T,\\,{\\rm\\,No\\,}\\nu}^{z_=10^6}"
          << " " << "W_{T,\\,{\\rm\\,No\\,}\\nu}^{z_=10^7}"
          << " " << "W_T^{z_=10^3}"
          << " " << "W_T^{z_=10^4}"
          << " " << "W_T^{z_=10^5}"
          << " " << "W_T^{z_=10^6}"
          << " " << "W_T^{z_=10^7}"
          << endl;
    for (size_t i=0; i<n_eval; i++)
    {
        double k_eval = kvec[i];
        ofile << k_eval;
        nu_kD = false;
        ofile << " " << window_T_approx(k_eval, k_eval, 1.0e3, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e4, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e5, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e6, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e7, 1.0e9);
        nu_kD = true;
        ofile << " " << window_T_approx(k_eval, k_eval, 1.0e3, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e4, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e5, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e6, 1.0e9)
              << " " << window_T_approx(k_eval, k_eval, 1.0e7, 1.0e9)
              << endl;
        cout << 100.0*i/n_eval << "%" << endl;
    }

    ofile.close();
    return;
}

void T2_approx::window_samek_full_output(string name)
{
    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::window_samek_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->kpts;
    vector<double> kvec(n_eval);
    init_xarr(params->kmin, params->kmax, &kvec[0], n_eval, 1, 0);
    vector<double> zvals{1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7};

    ofile << "# k\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " " << "W_T^{z_=10^3}"
          << " " << "W_T^{z_=10^4}"
          << " " << "W_T^{z_=10^5}"
          << " " << "W_T^{z_=10^6}"
          << " " << "W_T^{z_=10^7}"
          << endl;

    vector<vector<double>> window_k_z;
    window_k_z = window_T_full_parallel(kvec, zvals, 1.0e9);

    for (size_t i=0; i<n_eval; i++)
    {
        double k_eval = kvec[i];
        ofile << k_eval;
        ofile << " " << window_k_z[i][0]
              << " " << window_k_z[i][1]
              << " " << window_k_z[i][2]
              << " " << window_k_z[i][3]
              << " " << window_k_z[i][4]
              << endl;
    }

    ofile.close();
    return;
}
