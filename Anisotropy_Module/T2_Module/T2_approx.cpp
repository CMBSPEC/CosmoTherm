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
#include "routines.h"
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

void T2_approx::init_splines(bool force_gen)
{
    allocate_splines();

    if (force_gen || !does_file_exist("Anisotropy_Module/T2_Module/spline_data/cosmology_spline.dat"))
    {
        // setup splines for eta and kD
        int n_spline = 20000;
        vector<double> log_a(n_spline);
        vector<double> trivial{0.0, 0.0, 0.0};
        // Indices: eta, kd, rs
        vector<vector<double>> grid(3);

        init_xarr(log(1.0e-15), log(1.0), &log_a[0], n_spline, 0, 0);

        for(int i=0; i<n_spline; i++)
        {
            double z = 1.0/exp(log_a[i]) - 1.0;
            grid[0].push_back(log(cosm_ptr->eta(z)/const_Mpc));
            grid[1].push_back(log(cosm_ptr->k_D(z)*const_Mpc));
            grid[2].push_back(log(cosm_ptr->r_s(z)/const_Mpc));
        }

        output_grid(grid, log_a, trivial, "Anisotropy_Module/T2_Module/spline_data/cosmology_spline.dat");

        update_spline_coeffies_JC(mem_index_eta, n_spline, &log_a[0], &grid[0][0], "T2_approx::eta");
        update_spline_coeffies_JC(mem_index_kD, n_spline, &log_a[0],  &grid[1][0], "T2_approx::kD");
        update_spline_coeffies_JC(mem_index_rs, n_spline, &log_a[0],  &grid[2][0], "T2_approx::rs");

        log_a.clear();
        grid.clear();
    }
    else
    {
        auto tmp = read_grid("Anisotropy_Module/T2_Module/spline_data/cosmology_spline.dat");
        vector<double> log_a = get<0>(tmp);
        vector<vector<double>> grid = get<2>(tmp);

        update_spline_coeffies_JC(mem_index_eta, log_a.size(), &log_a[0], &grid[0][0], "T2_approx::eta");
        update_spline_coeffies_JC(mem_index_kD, log_a.size(), &log_a[0],  &grid[1][0], "T2_approx::kD");
        update_spline_coeffies_JC(mem_index_rs, log_a.size(), &log_a[0],  &grid[2][0], "T2_approx::rs");

        log_a.clear();
        grid.clear();
    }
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
// Spline generators
void T2_approx::generate_WT_approx_spline(int nk, int ndk, string fname)
{
    vector<double> kx(nk);
    vector<double> dky(ndk);
    vector<vector<double>> window(dky.size());

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dky[0], dky.size(), 1, 0);

    for (size_t i=0; i<dky.size(); i++)
    {
        vector<double> tmp(kx.size());
        for (size_t j=0; j<kx.size(); j++)
            tmp[j] = window_T_approx(kx[j], kx[j]*(1.0+dky[i]), 1.0e4, 1.0e20);
        window[i] = tmp;
        tmp.clear();
        cout << 100.0*(i+1)/dky.size() << "%" << endl;
    }

    output_grid(window, kx, dky, fname);
    kx.clear();
    dky.clear();
    window.clear();
}

void T2_approx::generate_T2_full_spline(int nz, int nk)
{
    vector<double> kvec(nk);
    vector<vector<double>> T2vals(nk);
    vector<vector<double>> zvals(nk);
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kvec[0], nk, 1, 0);

    Anisotropies* Aniso_solvers = new Anisotropies[omp_get_max_threads()];
    for (int i=0; i<omp_get_max_threads(); i++)
        Aniso_solvers[i].init(params, cosm_ptr);

    int k_counter = 0;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(guided) \
        shared(cout, Aniso_solvers, kvec, k_counter, T2vals, nz, zvals)
#endif
        for (size_t i=0; i<kvec.size(); i++)
        {
            Anisotropies* Aniso = &Aniso_solvers[omp_get_thread_num()];
            Aniso->set_k(kvec[i]);

            auto zs = full_aniso_z_range(kvec[i], cosm_ptr, params);
            vector<double> ztmp(nz);
            init_xarr(get<0>(zs), get<1>(zs), &ztmp[0], nz, 1, 0);

            vector<Aniso_solution_data> solution_data;
            Aniso->solve_anisotropy(ztmp, &solution_data);

            vector<double> tmp(nz);
            for (int i=0; i<nz; i++)
                tmp[i] = solution_data[i].get_Theta(2);

            zvals[i] = ztmp;
            T2vals[i] = tmp;

            solution_data.clear();
            tmp.clear();
            ztmp.clear();
#ifdef OPENMP_ACTIVATED
#pragma omp critical
#endif
	    {
	    	k_counter++;
            cout << kvec[i] << ": " << k_counter << "/" << kvec.size() << endl;
	    }
	}

    delete[] Aniso_solvers;

    vector<double> trivial_vec(nz);
    init_xarr(1.0, 10.0, &trivial_vec[0], nz, 0, 0);

    output_grid(T2vals, trivial_vec, kvec, "Anisotropy_Module/T2_Module/spline_data/T2_spline_full.dat");
    output_grid(zvals, trivial_vec, kvec, "Anisotropy_Module/T2_Module/spline_data/T2_zvals_spline_full.dat");
}

/*
void T2_approx::generate_WT_full_spline(int nk, int ndk, string fname)
{
    //load_T2_spline();

    vector<double> kx(nk);
    vector<double> dky(ndk);
    vector<vector<double>> window(dky.size());
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0], kx.size(), 1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dky[0], dky.size(), 1, 0);

    for (size_t i=0; i<dky.size(); i++)
    {
        vector<double> tmp(kx.size());
        for (size_t j=0; j<kx.size(); j++)
            tmp[j] = window_T_full(kx[j], kx[j]*(1.0+dky[i]), 1.0e4, 1.0e13);
        window[i] = tmp;
        tmp.clear();
    }

    output_grid(window, kx, dky, fname);
    kx.clear();
    dky.clear();
    window.clear();
}
*/

void T2_approx::generate_WT_full_spline(int nk, int ndk, string fname)
{
    vector<double> kx(nk);
    vector<double> dky(ndk);
    // [TODO] Need a vector of these... Use a typedef for simplicity?
    // [TODO] zmin splines. zmax splines. Full spline.
    vector<vector<double>> window(kx.size());
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0], kx.size(), 1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dky[0], dky.size(), 1, 0);

    Anisotropies* Aniso_solvers = new Anisotropies[omp_get_max_threads()];
    for (int i=0; i<omp_get_max_threads(); i++)
        Aniso_solvers[i].init(params, cosm_ptr);

    for (size_t i=0; i<kx.size(); i++)
    {
        vector<double> zvec(50000);
        auto zrange = full_aniso_z_range(kx[i], cosm_ptr, params);
        init_xarr(get<0>(zrange), get<1>(zrange), &zvec[0], zvec.size(), 1, 0);

        vector<Aniso_solution_data> sol_data_k1;
        vector<double> T2_k1;
        Anisotropies* Aniso = &Aniso_solvers[0];
        Aniso->set_k(kx[i]);
        Aniso->solve_anisotropy(zvec, &sol_data_k1);

        for (size_t k=0; k<sol_data_k1.size(); k++)
            T2_k1.push_back(sol_data_k1[k].get_Theta(2));
        sol_data_k1.clear();

        vector<double> WT_row(dky.size());

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(guided) \
        shared(cout, Aniso_solvers, zvec, WT_row, kx, dky, T2_k1, i)
#endif
        for (size_t j=0; j<dky.size(); j++)
        {
            Anisotropies* Aniso = &Aniso_solvers[omp_get_thread_num()];
            Aniso->set_k(kx[i]*(1.0+dky[j]));

            vector<Aniso_solution_data> sol_data;
            vector<double> T2_k2;
            Aniso->solve_anisotropy(zvec, &sol_data);

            for (size_t k=0; k<sol_data.size(); k++)
                T2_k2.push_back(sol_data[k].get_Theta(2));
            sol_data.clear();

            vector<double> integrand;
            for (size_t k=0; k<T2_k1.size(); k++)
                integrand.push_back(15.0*cosm_ptr->dtau_C_dz(zvec[k])*G_T(zvec[k])*T2_k1[k]*T2_k2[k]);

            // [TODO] Need to integrate with many zlims
            WT_row[j] = simple_integrate(zvec, integrand, 1.0e4, 1.0e13);
            integrand.clear();
        }
        window[i] = WT_row;
        WT_row.clear();
        cout << 100.0*(i+1)/kx.size() << "%" << endl;
    }
    delete[] Aniso_solvers;

    window = transpose_matrix(window);
    output_grid(window, kx, dky, fname);
    kx.clear();
    dky.clear();
    window.clear();
}

void T2_approx::generate_k2int_spline(int nk, int nk1, string fname)
{
    load_WT_spline();

    vector<double> kx(nk);
    vector<double> k1y(nk1);
    vector<vector<double>> k2int(k1y.size());

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &k1y[0], k1y.size(), 1, 0);

    for (size_t i=0; i<k1y.size(); i++)
    {
        vector<double> tmp(kx.size());
        int_var.k1 = k1y[i];
        for (size_t j=0; j<kx.size(); j++)
        {
            int_var.k3 = kx[j];
            tmp[j] = k2_integral();
        }
        k2int[i] = tmp;
        tmp.clear();
        cout << 100.0*(i+1)/k1y.size() << "%" << endl;
    }

    output_grid(k2int, kx, k1y, fname);
    kx.clear();
    k1y.clear();
    k2int.clear();
}

//============================================================================//
// Spline Loaders
void T2_approx::load_T2_spline()
{
    static bool generated_T2 = false;
    if (generated_T2) return;
    generated_T2 = true;

    auto tmp = read_grid("Anisotropy_Module/T2_Module/spline_data/T2_spline_full.dat");
    vector<double> lnk = log_arr(get<1>(tmp));
    vector<vector<double>> T2_grid = get<2>(tmp);
    tmp = read_grid("Anisotropy_Module/T2_Module/spline_data/T2_zvals_spline_full.dat");
    vector<vector<double>> z_grid = get<2>(tmp);

    for (size_t i=0; i<lnk.size(); i++)
        mem_indices_T2.push_back(set_trivial_spline("T2_approx::T2_" + to_string(i)));

    for (size_t i=0; i<lnk.size(); i++)
    {
        vector<double> zvec;
        vector<double> T2vec;
        for (int j=(int)z_grid[i].size()-1; j>=0; j--)
        {
            zvec.push_back(log(z_grid[i][j]));
            T2vec.push_back(T2_grid[i][j]);
        }

        update_spline_coeffies_JC(mem_indices_T2[i], zvec.size(), &zvec[0], &T2vec[0], "T2_approx::T2_" + to_string(i));
        T2_spl_lnk.push_back(lnk[i]);
        T2_spl_z_lims.push_back(make_tuple(zvec[zvec.size()-1], zvec[0]));
    }


    lnk.clear();
    T2_grid.clear();
    z_grid.clear();
}

void T2_approx::load_WT_spline(string fname)
{
    static bool generated_WT = false;
    if (generated_WT) return;
    generated_WT = true;

    if (fname == "-1") fname = int_var.WT_fname;

    cout << "Loading WT data from " << fname << endl;

    auto tmp = read_grid(fname);
    vector<double> lnkx = log_arr(get<0>(tmp));
    vector<double> lndky = log_arr(get<1>(tmp));
    vector<vector<double>> grid = get<2>(tmp);

    for (size_t i=0; i<lnkx.size(); i++)
        mem_indices_WT.push_back(set_trivial_spline("T2_approx::WT_" + to_string(i)));

    for (size_t i=0; i<lnkx.size(); i++)
    {
        vector<double> vertical_data;
        vertical_data = get_col(grid, i);
        update_spline_coeffies_JC(mem_indices_WT[i], lndky.size(), &lndky[0], &vertical_data[0], "T2_approx::WT_" + to_string(i));
        WT_spl_lnkx.push_back(lnkx[i]);
        vertical_data.clear();
    }

    lnkx.clear();
    lndky.clear();
    grid.clear();
}

void T2_approx::load_k2int_spline(string fname)
{
    static bool generated_k2int = false;
    if (generated_k2int) return;
    generated_k2int = true;

    if (fname == "-1") fname = int_var.k2_fname;

    auto tmp = read_grid(fname);
    vector<double> lnkx = log_arr(get<0>(tmp));
    vector<double> lnky1 = log_arr(get<1>(tmp));
    vector<vector<double>> grid = get<2>(tmp);

    for (size_t i=0; i<lnkx.size(); i++)
        mem_indices_k2int.push_back(set_trivial_spline("T2_approx::k2int_" + to_string(i)));

    for (size_t i=0; i<lnkx.size(); i++)
    {
        vector<double> vertical_data;
        vertical_data = get_col(grid, i);
        update_spline_coeffies_JC(mem_indices_k2int[i], lnky1.size(), &lnky1[0], &vertical_data[0], "T2_approx::k2int_" + to_string(i));
        k2int_spl_lnkx.push_back(lnkx[i]);
        vertical_data.clear();
    }

    lnkx.clear();
    lnky1.clear();
    grid.clear();
}

//============================================================================//
// Spline accessors
double T2_approx::eta_spl(double z)
{
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_eta));
}

double T2_approx::kD_spl(double z)
{
    double T_Mev = cosm_ptr->Get_T_CMB_eV(z)/1.0e+6;
    if (nu_kD && T_Mev>1.5)
        return 5.0e+4*pow(T_Mev, 2.7);
    if (nu_kD && z > 8.7e+6)
        return 1.0e+5;
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_kD));
}

double T2_approx::rs_spl(double z)
{
    return exp(calc_spline_JC(log(1.0/(1.0+z)), mem_index_rs));
}

double T2_approx::T2_full_spl(double k, double z)
{
    double lnk=log(k);
    double lnz=log(z);

    if (k <= int_var.WT_kmin*(1.0+1.0e-6)) lnk=log(int_var.WT_kmin*(1.0+1.0e-6));
    else if (k >= int_var.WT_kmax*(1.0-1.0e-6)) return 0.0;

    // interpolate result
    long unsigned int j_mem=0;
    locate_JC(&T2_spl_lnk[0], T2_spl_lnk.size(), lnk, &j_mem);
    //if (lnz >= get<0>(T2_spl_z_lims[j_mem]) || lnz <= get<1>(T2_spl_z_lims[j_mem])) return 0.0;

    int nint=4;
    vector<double> lka(nint), T2(nint);
    while(j_mem>=T2_spl_lnk.size()-nint) j_mem--;

    for(int k=0; k<nint; k++)
    {
        lka[k]=T2_spl_lnk[k+j_mem];
        if (lnz >= get<0>(T2_spl_z_lims[k+j_mem]) || lnz <= get<1>(T2_spl_z_lims[k+j_mem]))
            T2[k] = 0;
        else
            T2[k] = calc_spline_JC(lnz, mem_indices_T2[k+j_mem]);
    }

    double y, dy;
    polint_JC(&lka[0], &T2[0], nint, lnk, nint-1, &y, &dy);

    return y;
}

double T2_approx::WT_spl(double k1, double k2)
{
    if(k1>k2) return WT_spl(k2, k1);

    double lnk=log(k1);
    double lnDk=log(k2/k1-1.0);

    // make sure not to run out of boundaries
    if(k2/k1-1.0<=int_var.WT_dkmin*(1.0+1.0e-6)) lnDk=log(int_var.WT_dkmin*(1.0+1.0e-6));
    else if(k2/k1-1.0>=int_var.WT_dkmax*(1.0-1.0e-6) ) return 0.0;

    if (k1<=int_var.WT_kmin*(1.0+1.0e-6)) lnk=log(int_var.WT_kmin*(1.0+1.0e-6));
    else if (k1>=int_var.WT_kmax*(1.0-1.0e-6)) return 0.0;


    // interpolate result
    long unsigned int j_mem=0;
    locate_JC(&WT_spl_lnkx[0], WT_spl_lnkx.size(), lnk, &j_mem);

    int nint=4;
    vector<double> lka(nint), Wa(nint);
    while(j_mem>=WT_spl_lnkx.size()-nint) j_mem--;

    for(int k=0; k<nint; k++)
    {
        lka[k]=WT_spl_lnkx[k+j_mem];
        Wa[k]=calc_spline_JC(lnDk, mem_indices_WT[k+j_mem]);
    }

    double y, dy;
    polint_JC(&lka[0], &Wa[0], nint, lnk, nint-1, &y, &dy);

    return y;
}

double T2_approx::k2int_spl(double k, double k1)
{
    double lnk=log(k);
    double lnk1=log(k1);

    // make sure not to run out of boundaries
    if(k <= int_var.WT_kmin*(1.0+1.0e-6)) lnk=log(int_var.WT_kmin*(1.0+1.0e-6));
    else if(k >= int_var.WT_kmax*(1.0-1.0e-6) ) lnk=log(int_var.WT_kmax*(1.0-1.0e-6));

    if(k1 <= int_var.WT_kmin*(1.0+1.0e-6)) lnk1=log(int_var.WT_kmin*(1.0+1.0e-6));
    else if(k1 >= int_var.WT_kmax*(1.0-1.0e-6) ) lnk1=log(int_var.WT_kmax*(1.0-1.0e-6));

    // interpolate result
    long unsigned int j_mem=0;
    locate_JC(&k2int_spl_lnkx[0], k2int_spl_lnkx.size(), lnk, &j_mem);

    int nint=4;
    vector<double> lka(nint), Wa(nint);
    while(j_mem>=k2int_spl_lnkx.size()-nint) j_mem--;

    for(int k=0; k<nint; k++)
    {
        lka[k]=k2int_spl_lnkx[k+j_mem];
        Wa[k]=calc_spline_JC(lnk1, mem_indices_k2int[k+j_mem]);
    }

    double y, dy;
    polint_JC(&lka[0], &Wa[0], nint, lnk, nint-1, &y, &dy);

    return y;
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

double T2_approx::theta_2(double k, double z)
{
    double f_nu_0 = (cosm_ptr->Get_O_rel()-cosm_ptr->Get_O_g())/cosm_ptr->Get_O_rel();
    double D = 1.0/(1.0+4.0/15.0*f_nu_0);
    //double rs = eta_spl(z)/pow(3.0, 0.5);
    double rs = rs_spl(z);
    return 8.0/15.0*(1.0+z)*k*D*const_cl/const_Mpc/cosm_ptr->dtau_C_dz(z)/cosm_ptr->dz_dt(z)/pow(3.0, 0.5)*sin(k*rs)*exp(-pow(k/kD_spl(z), 2.0));
}

double T2_approx::theta2_2_approx(double k1, double k2, double z)
{
    double f_nu_0 = (cosm_ptr->Get_O_rel()-cosm_ptr->Get_O_g())/cosm_ptr->Get_O_rel();
    double D = 1.0/(1.0+4.0/15.0*f_nu_0);
    double rs = rs_spl(z);
    double fac = k1*k2*pow(8.0/15.0*(1.0+z)*D*const_cl/const_Mpc/cosm_ptr->dtau_C_dz(z)/cosm_ptr->dz_dt(z), 2.0)/3.0;
    double trig_fac = cos((k1-k2)*rs)/2.0; //- cos((k1+k2)*rs)/2.0;
    return fac*trig_fac*exp(-(k1*k1 + k2*k2)*pow(kD_spl(z), -2.0));
}

//============================================================================//
// Approximate integrated quantities
double T2_approx::window_T_approx(double k1, double k2, double z, double zmax)
{
    int_var.WT_k1 = min(k1, k2);
    int_var.WT_k2 = max(k1, k2);
    k1 = int_var.WT_k1;
    k2 = int_var.WT_k2;

    double rval = 0.0;
    int neval = 0;
    double zl, zh;

    zl = min(z_from_kD_Mpc(k1, params), z_from_kD_Mpc(k2, params))/50.0;
    zh = max(z_from_kD_Mpc(k1, params), z_from_kD_Mpc(k2, params))*50.0;
    zl = max(zl, z);
    zh = min(zh, zmax);

    auto integrand = [](double logz, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double z = exp(logz);
        double k1 = obj->int_var.WT_k1;
        double k2 = obj->int_var.WT_k2;
        double fac = -15.0*obj->cosm_ptr->dtau_C_dz(z);

        return fac*obj->G_T(z)*obj->theta2_2_approx(k1, k2, z)*z;
    };

    rval = 0.0;
    Integrate_using_Chebyshev(log(zl), log(zh), -int_var.int_power, 1.0, 1.0, integrand, this, &neval, &rval);
    return rval;
}

double T2_approx::window_T_full(double k1, double k2, double z, double zmax)
{
    int_var.WT_k1 = min(k1, k2);
    int_var.WT_k2 = max(k1, k2);
    k1 = int_var.WT_k1;
    k2 = int_var.WT_k2;

    auto zk1 = full_aniso_z_range(k1, cosm_ptr, params);
    auto zk2 = full_aniso_z_range(k2, cosm_ptr, params);
    double zh = min(get<0>(zk1), get<0>(zk2));
    double zl = max(get<1>(zk1), get<1>(zk2));

    // [TODO] [TKITE] Fix z space selection

    // Monopole dominates for ~1/2 of life
    //zh = zh - exp(log(zh) - log(zl) );

    zl = min(z_from_kD_Mpc(k1, params), z_from_kD_Mpc(k2, params))/50.0;
    zh = max(z_from_kD_Mpc(k1, params), z_from_kD_Mpc(k2, params))*50.0;

    zh = min(zh, zmax);
    zl = max(zl, z);

    auto integrand = [](double logz, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double z = exp(logz);
        double k1 = obj->int_var.WT_k1;
        double k2 = obj->int_var.WT_k2;
        double fac = -15.0*obj->cosm_ptr->dtau_C_dz(z);

        return fac*obj->G_T(z)*obj->T2_full_spl(k1, z)*obj->T2_full_spl(k2, z)*z;
    };

    double rval = 0.0;
    int neval = 0;
    Integrate_using_Chebyshev(log(zl), log(zh), -int_var.int_power, 1.0, 1.0, integrand, this, &neval, &rval);
    return rval;
}

double T2_approx::k2_integral()
{
    auto integrand_k2 = [](double logk, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double k1 = obj->int_var.k1;
        double k2 = exp(logk);
        double k3 = obj->int_var.k3;

        obj->int_var.k2 = k2;

        double fac = k1*k1/(k2*k3);

        return fac*pow(obj->WT_spl(k1, k2), 2.0);
    };

    double k1 = int_var.k1;
    double k3 = int_var.k3;
    //double kmin = fabs(k1-k3);
    //double kmax = k1+k3;

    //double kmin=max(0.1, fabs(k1-k3)), kmax=min(k1+k3, 1.0e+6);
    double kmin=fabs(k1-k3), kmax=k1+k3;

    if (kmin == 0) return 0.0;

    double rval = 0.0;
    int neval = 0;
    Integrate_using_Chebyshev(log(kmin), log(kmax), -int_var.int_power, 1.0, 1.0, integrand_k2, this, &neval, &rval);
    return 0.5*rval;
}

double T2_approx::P_T_approx(double k, double z, double zmax)
{
    int_var.k3 = k;

    auto integrand_k1 = [](double logk, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double k1 = exp(logk);
        obj->int_var.k1 = k1;

        return obj->k2int_spl(obj->int_var.k3, k1)/(k1*k1*k1);
    };

    return 4.0*PI*PI*patterson_in_regs(log(int_var.WT_kmin), log(int_var.WT_kmax), 1.0e-5, 1.0e-200, integrand_k1, this, 200, 0);
}


//============================================================================//
// Full integrated quantities
/*
vector<double> T2_approx::window_T_full(double k1, double k2, vector<double> zs, double zmax)
{
    auto zk1 = full_aniso_z_range(k1, cosm_ptr, params);
    auto zk2 = full_aniso_z_range(k2, cosm_ptr, params);
    double zh = max(get<0>(zk1), get<0>(zk2));
    double zl = min(get<1>(zk1), get<1>(zk2));

    vector<double> zvec(params->zpts);
    vector<Aniso_solution_data> sol_data_k1;
    vector<Aniso_solution_data> sol_data_k2;
    vector<double> theta_2_k1;
    vector<double> theta_2_k2;
    init_xarr(zh, zl, &zvec[0], params->zpts, 1, 0);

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

    vector<double> integrand(params->zpts);
    for (int i=0; i<params->zpts; i++)
        integrand[i] = 15.0*cosm_ptr->dtau_C_dz(zvec[i])*G_T(zvec[i])*theta_2_k1[i]*theta_2_k2[i];

    vector<double> rval(zs.size());
    for (size_t i=0; i<zs.size(); i++)
        rval[i] = simple_integrate(zvec, integrand, zs[i], zmax);

    zvec.clear();
    integrand.clear();
    theta_2_k1.clear();
    theta_2_k2.clear();
    return rval;
}

vector<vector<double>> T2_approx::window_T_full_parallel(vector<double> kvec1, vector<double> kvec2, vector<double> zs, double zmax)
{
    vector<vector<double>> rval(kvec1.size());

    T2_approx* solvers = new T2_approx[omp_get_max_threads()];
    for (int i=0; i<omp_get_max_threads(); i++)
        solvers[i].init(params, cosm_ptr);

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(guided) \
        shared(cout, solvers, rval, kvec1, kvec2, zs, zmax)
#endif
    for (size_t i=0; i<kvec1.size(); i++)
    {
        rval[i] = solvers[omp_get_thread_num()].window_T_full(kvec1[i], kvec2[i], zs, zmax);
    }
    delete[] solvers;
    return rval;
}
*/

//============================================================================//
// Output functions
void T2_approx::debug_output(string name)
{
    load_WT_spline();
    load_T2_spline();

    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::debug_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->zpts;
    double k_eval = params->kmax;
    vector<double> zvec(n_eval);
    auto z_range = full_aniso_z_range(k_eval, cosm_ptr, params);
    init_xarr(get<0>(z_range), get<1>(z_range), &zvec[0], n_eval, 1, 0);

    vector<Aniso_solution_data> sol_data;
    aniso_solver->set_k(k_eval);
    aniso_solver->solve_anisotropy(zvec, &sol_data);
    nu_kD = true;

    ofile << "# z"
          << " " << "\\eta\\,\\,[{\\rm\\,Mpc}]"
          << " " << "k_D\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " " << "J_{bb\\rm}"
          << " " << "G_T"
          << " " << "\\frac{1}{\\dot{\\tau}aH}"
          << " " << "\\mathcal{T}^{\\rm\\,Approx}_2"
          << " " << "\\mathcal{T}^{\\rm\\,Full}_2"
          << " " << "\\mathcal{T}^{\\rm\\,spl}_2"
          << endl;
    for (size_t i=0; i<n_eval; i++)
    {
        double z_eval = zvec[i];
        ofile << z_eval
              << " " << eta_spl(z_eval)
              << " " << kD_spl(z_eval)
              << " " << J_bb(z_eval)
              << " " << G_T(z_eval)
              << " " << 1.0/cosm_ptr->dtau_C_dz(z_eval)/(1.0+z_eval)/(1.0+z_eval)
              << " " << theta_2(k_eval, z_eval)
              << " " << sol_data[i].get_Theta(2)
              << " " << T2_full_spl(k_eval, z_eval)
              << endl;
    }

    sol_data.clear();
    ofile.close();
    return;
}

void T2_approx::window_samek_approx_output(string name)
{
    load_WT_spline();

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
        ofile << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval);
        nu_kD = true;
        ofile << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval)
              << " " << WT_spl(k_eval, k_eval)
              << endl;
        cout << 100.0*i/n_eval << "%" << endl;
    }

    ofile.close();
    return;
}

/*
void T2_approx::window_samek_full_output(string name)
{
    load_WT_spline();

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
    window_k_z = window_T_full_parallel(kvec, zvals, 1.0e10);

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
*/

void T2_approx::window_mixk_approx_output(string name)
{
    load_WT_spline();

    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::window_mixk_approx_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->kpts;
    vector<double> kvec(n_eval);
    init_xarr(params->kmin, params->kmax, &kvec[0], n_eval, 1, 0);

    ofile << "# k\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " \\Delta\\,k/k=0"
          << " \\Delta\\,k/k=10^{-5}"
          << " \\Delta\\,k/k=10^{-4}"
          << " \\Delta\\,k/k=10^{-3}"
          << " \\Delta\\,k/k=5\\times10^{-3}"
          << " \\Delta\\,k/k=10^{-2}"
          << " \\Delta\\,k/k=5\\times10^{-2}"
          << " \\Delta\\,k/k=10^{-1}"
          << " \\Delta\\,k/k=1"
          << endl;

    for (size_t i=0; i<n_eval; i++)
    {
        double k_eval = kvec[i];
        ofile << k_eval
              << " " << WT_spl(k_eval, k_eval*(1.0 + 0.0)   )
              << " " << WT_spl(k_eval, k_eval*(1.0 + 1.0e-5))
              << " " << WT_spl(k_eval, k_eval*(1.0 + 1.0e-4))
              << " " << WT_spl(k_eval, k_eval*(1.0 + 1.0e-3))
              << " " << WT_spl(k_eval, k_eval*(1.0 + 5.0e-3))
              << " " << WT_spl(k_eval, k_eval*(1.0 + 1.0e-2))
              << " " << WT_spl(k_eval, k_eval*(1.0 + 5.0e-2))
              << " " << WT_spl(k_eval, k_eval*(1.0 + 1.0e-1))
              << " " << WT_spl(k_eval, k_eval*(1.0 + 1.0)   )
              << endl;
    }

    ofile.close();
    return;
}

/*
void T2_approx::window_mixk_full_output(string name)
{
    load_WT_spline();

    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::window_mixk_full_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->kpts;
    vector<double> kvec1(n_eval);
    vector<double> kvec2(n_eval);
    init_xarr(params->kmin, params->kmax, &kvec1[0], n_eval, 1, 0);
    vector<double> deltas{0.0, 1.0e-3, 5.0e-3};

    vector<vector<double>> window_k_deltak;
    for (size_t i=0; i<deltas.size(); i++)
    {
        for (size_t j=0; j<kvec2.size(); j++)
            kvec2[j] = kvec1[j]*(1.0 + deltas[i]);

        window_k_deltak.push_back(window_T_full_parallel(kvec1, kvec2, 1.0e3, 1.0e10));
    }

    ofile << "# k\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " " << "\\Delta\\,k/k=0"
          << " " << "\\Delta\\,k/k=10^{-3}"
          << " " << "\\Delta\\,k/k=5\\times10^{-3}"
          << endl;

    for (size_t i=0; i<n_eval; i++)
    {
        double k_eval = kvec1[i];
        ofile << k_eval;
        ofile << " " << window_k_deltak[0][i]
              << " " << window_k_deltak[1][i]
              << " " << window_k_deltak[2][i]
              << endl;
    }

    window_k_deltak.clear();
    ofile.close();
    return;
}
*/

void T2_approx::window_dk_grid_output(string name)
{
    load_WT_spline();

    vector<double> kx(1024);
    vector<double> dky(1024);
    vector<vector<double>> window(dky.size());
    init_xarr(params->kmin, params->kmax, &kx[0], kx.size(), 1, 0);
    init_xarr(1.0e-4, 1.0e0, &dky[0], dky.size(), 1, 0);

    for (size_t i=0; i<dky.size(); i++)
    {
        vector<double> tmp(kx.size());
        for (size_t j=0; j<kx.size(); j++)
            tmp[j] = WT_spl(kx[j], (1.0+dky[i])*kx[j]);
        window[i] = tmp;
        cout << 100.0*(i+1)/dky.size() << "%" << endl;
    }

    output_grid(window, kx, dky, params->path + name + params->addname + ".dat");
    return;
}

void T2_approx::k2_grid_output(string name)
{
    load_k2int_spline();

    size_t n_eval = params->kpts;
    vector<double> kvec_x(n_eval);
    vector<double> kvec_y(n_eval);
    vector<vector<double>> window(kvec_y.size());
    init_xarr(params->kmin, params->kmax, &kvec_x[0], n_eval, 1, 0);
    init_xarr(params->kmin, params->kmax, &kvec_y[0], n_eval, 1, 0);

    for (size_t i=0; i<kvec_y.size(); i++)
    {
        vector<double> tmp(kvec_x.size());
        for (size_t j=0; j<kvec_x.size(); j++)
        {
            tmp[j] = k2int_spl(kvec_x[j], kvec_y[i]);
        }
        window[i] = tmp;
        cout << 100.0*(i+1)/kvec_y.size() << "%" << endl;
    }

    output_grid(window, kvec_x, kvec_y, params->path + name + params->addname + ".dat");
    return;
}

void T2_approx::PT_output(string name)
{
    load_k2int_spline();

    ofstream ofile;
    string fname = params->path + name + params->addname + ".dat";

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::PT_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->kpts;
    vector<double> kvec(n_eval);
    init_xarr(params->kmin, params->kmax, &kvec[0], n_eval, 1, 0);

    ofile << "# k\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " " << "\\mathcal{P}^{(2)}_T(k)"
          //<< " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^4"
          //<< " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^3"
          //<< " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^5"
          //<< " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^6"
          //<< " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^7"
          << endl;

    for (size_t i=0; i<n_eval; i++)
    {
        double k_eval = kvec[i];
        ofile << k_eval
              //<< " " << P_T_approx(k_eval, 1.0e3, 1.0e10)
              //<< " " << P_T_approx(k_eval, 1.0e4, 1.0e10)
              //<< " " << P_T_approx(k_eval, 1.0e5, 1.0e10)
              //<< " " << P_T_approx(k_eval, 1.0e6, 1.0e10)
              << " " << P_T_approx(k_eval, 1.0e7, 1.0e10)
              << endl;
        cout << 100.0*(i+1)/n_eval << "%" << endl;
    }

    ofile.close();
    return;
}
