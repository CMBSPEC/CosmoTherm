//============================================================================//
// Author: Tom Kite (Sept 2021)                                               //
// Last modification: Dec 2021                                                //
// University of Manchester                                                   //
// All rights reserved.                                                       //
//============================================================================//

#include <iostream>
#include <string>
#include <fstream>
#include <algorithm>

#ifdef OPENMP_ACTIVATED
#include <omp.h>
#endif

#include "T2_approx.hpp"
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

    if (generated_WT_approx_slice)
        delete WT_approx_slice;

    if (generated_WT_approx_stack)
        delete WT_approx_stack;

    if (generated_WT_full_slice)
        delete WT_full_slice;

    if (generated_WT_full_stack)
        delete WT_full_stack;

    if (generated_k2int_approx_slice)
        delete k2int_approx_slice;

    if (generated_k2int_approx_stack)
        delete k2int_approx_stack;

    if (generated_k2int_full_slice)
        delete k2int_full_slice;

    if (generated_k2int_full_stack)
        delete k2int_full_stack;

    delete aniso_solver;
}

//============================================================================//
// Spline generators
void T2_approx::generate_WT_approx_spline(int nk, int ndk, string fname)
{
    if (fname == "-1")
        fname = int_var.WT_approx_slice_fname;

    vector<double> kx(nk);
    vector<double> dky(ndk);
    vector<vector<double>> window(dky.size());

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dky[0], dky.size(), 1, 0);

    for (size_t i=0; i<dky.size(); i++)
    {
        vector<double> tmp(kx.size());
        for (size_t j=0; j<kx.size(); j++)
            tmp[j] = window_T_approx(kx[j], kx[j]*(1.0+dky[i]), int_var.WT_zmin, int_var.WT_zmax);
        window[i] = tmp;
        tmp.clear();
        cout << 100.0*(i+1)/dky.size() << "%" << endl;
    }

    // Manual output
    ofstream ofile;
    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::generate_WT_approx_spline", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << kx.size() << " " << dky.size() << " "
          << int_var.WT_zmin << " " << int_var.WT_zmax << endl;

    for (size_t i=0; i<kx.size(); i++)
        ofile << kx[i] << " ";
    ofile << endl;

    for (size_t i=0; i<dky.size(); i++)
        ofile << dky[i] << " ";
    ofile << endl;

    for (size_t i=0; i<dky.size(); i++)
    {
        for (size_t j=0; j<kx.size(); j++)
            ofile << window[i][j] << " ";
        ofile << endl;
    }

    ofile.close();

    kx.clear();
    dky.clear();
    window.clear();
}

void T2_approx::generate_WT_full_spline(int nk, int ndk, string fname)
{
    if (fname == "-1")
        fname = int_var.WT_full_slice_fname;

    vector<double> kx(nk);
    vector<double> dky(ndk);
    vector<vector<double>> window(kx.size());
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0], kx.size(), 1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dky[0], dky.size(), 1, 0);

    int nthreads=1;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<Anisotropies> Aniso_solvers(nthreads);
    for (int i=0; i<nthreads; i++) Aniso_solvers[i].init(params, cosm_ptr);

    for (size_t i=0; i<kx.size(); i++)
    {
        vector<double> zvec(20000);
        init_xarr(get<0>(full_aniso_z_range(kx[i]*(1.0+int_var.WT_dkmax), cosm_ptr, params)),
                  get<1>(full_aniso_z_range(kx[i], cosm_ptr, params)),
                  &zvec[0], zvec.size(), 1, 0);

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
            int thread_num=0;
#ifdef OPENMP_ACTIVATED
            thread_num=omp_get_thread_num();
#endif
            Anisotropies* Aniso = &Aniso_solvers[thread_num];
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

            WT_row[j] = simple_integrate(zvec, integrand, int_var.WT_zmin, int_var.WT_zmax);
            integrand.clear();
        }
        window[i] = WT_row;
        WT_row.clear();
        cout << 100.0*(i+1)/kx.size() << "%" << endl;
    }

    Aniso_solvers.clear();

    window = transpose_matrix(window);
    // [TODO] [TKITE] FIX THIS TRIVIAL OUTPUT
    output_grid(window, kx, dky, fname);
    kx.clear();
    dky.clear();
    window.clear();
}

void T2_approx::generate_k2int_approx_spline(int nk, int nk1, string fname)
{
    if (fname == "-1")
        fname = int_var.k2int_approx_slice_fname;

    load_WT_approx_spline();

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
            tmp[j] = k2_approx_integral();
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

void T2_approx::generate_k2int_full_spline(int nk, int nk1, string fname)
{
    if (fname == "-1")
        fname = int_var.k2int_full_slice_fname;

    load_WT_approx_spline();
    load_WT_full_spline();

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
            tmp[j] = k2_full_integral();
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
// Stack generators
void T2_approx::generate_WT_stack_approx(int nk, int ndk, int ndz, string foldername)
{
    if (foldername == "-1")
        foldername = int_var.WT_approx_stack_fname;

    vector<double> kx(nk);
    vector<double> dky(ndk);
    vector<double> zvals(ndz+1);

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dky[0], dky.size(), 1, 0);
    init_xarr(int_var.WT_zmin, int_var.WT_zmax, &zvals[0], zvals.size(), 1, 0);

    for (size_t zz=1; zz<zvals.size(); zz++)
    {
        vector<vector<double>> window(dky.size());
        for (size_t i=0; i<dky.size(); i++)
        {
            vector<double> tmp(kx.size());
            for (size_t j=0; j<kx.size(); j++)
            tmp[j] = window_T_approx(kx[j], kx[j]*(1.0+dky[i]), zvals[zz-1], zvals[zz]);
            window[i] = tmp;
            tmp.clear();
            cout << 100.0*(zz+1)/zvals.size() << "%; "
                 << 100.0*(i+1)/dky.size() << "%"
                 << endl;
        }

        ofstream ofile;
        string fname = foldername + "interpolation_slice_" + to_string(zz-1) + ".dat";
        ofile.open(fname.c_str());
        if(!ofile) throw_error("T2_approx::generate_WT_stack_approx", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << kx.size() << " " << dky.size() << " "
              << zvals[zz-1] << " " << zvals[zz] << endl;

        for (size_t i=0; i<kx.size(); i++)
            ofile << kx[i] << " ";
        ofile << endl;

        for (size_t i=0; i<dky.size(); i++)
            ofile << dky[i] << " ";
        ofile << endl;

        for (size_t i=0; i<dky.size(); i++)
        {
            for (size_t j=0; j<kx.size(); j++)
                ofile << window[i][j] << " ";
            ofile << endl;
        }

        ofile.close();
        window.clear();
    }

    kx.clear();
    dky.clear();
    zvals.clear();
}

void T2_approx::generate_WT_stack_full(int nk, int ndk, int ndz, string foldername)
{
    if (foldername == "-1")
        foldername = int_var.WT_full_stack_fname;

    vector<double> kx(nk);
    vector<double> dky(ndk);
    vector<double> zvals(ndz+1);
    vector<vector<vector<double>>> windows;
    windows.resize(ndz);
    for (int i=0; i<ndz; i++)
    {
        windows[i].resize(ndk);
        for (int j=0; j<ndk; j++)
            windows[i][j].resize(nk);
    }

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dky[0], dky.size(), 1, 0);
    init_xarr(int_var.WT_zmin, int_var.WT_zmax, &zvals[0], zvals.size(), 1, 0);

    int nthreads=1;
#ifdef OPENMP_ACTIVATED
    nthreads=omp_get_max_threads();
#endif
    vector<Anisotropies> Aniso_solvers(nthreads);
    for (int i=0; i<nthreads; i++) Aniso_solvers[i].init(params, cosm_ptr);

    for (size_t i=0; i<kx.size(); i++)
    {
        vector<double> zvec(100000);
        init_xarr(get<0>(full_aniso_z_range(kx[i]*(1.0+int_var.WT_dkmax), cosm_ptr, params)),
                  get<1>(full_aniso_z_range(kx[i], cosm_ptr, params)),
                  &zvec[0], zvec.size(), 1, 0);

        vector<Aniso_solution_data> sol_data_k1;
        vector<double> T2_k1;
        Anisotropies* Aniso = &Aniso_solvers[0];
        Aniso->set_k(kx[i]);
        Aniso->solve_anisotropy(zvec, &sol_data_k1);

        for (size_t k=0; k<sol_data_k1.size(); k++)
            T2_k1.push_back(sol_data_k1[k].get_Theta(2));
        sol_data_k1.clear();

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for default(none), schedule(guided) \
        shared(cout, Aniso_solvers, zvec, kx, dky, zvals, windows, T2_k1, i)
#endif
        for (size_t j=0; j<dky.size(); j++)
        {
            int thread_num=0;
#ifdef OPENMP_ACTIVATED
            thread_num=omp_get_thread_num();
#endif
            Anisotropies* Aniso = &Aniso_solvers[thread_num];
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

            for (int k=1; k<(int)zvals.size(); k++)
                windows[k-1][j][i] = simple_integrate(zvec, integrand, zvals[k-1], zvals[k]);
            integrand.clear();
        }
        cout << 100.0*(i+1)/kx.size() << "%" << endl;
    }

    Aniso_solvers.clear();

    for (size_t zz=0; zz<windows.size(); zz++)
    {
        ofstream ofile;
        string fname = foldername + "interpolation_slice_" + to_string(zz) + ".dat";
        ofile.open(fname.c_str());
        if(!ofile) throw_error("T2_approx::generate_WT_stack_full", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << kx.size() << " " << dky.size() << " "
              << zvals[zz] << " " << zvals[zz+1] << endl;

        for (size_t i=0; i<kx.size(); i++)
            ofile << kx[i] << " ";
        ofile << endl;

        for (size_t i=0; i<dky.size(); i++)
            ofile << dky[i] << " ";
        ofile << endl;

        for (size_t i=0; i<dky.size(); i++)
        {
            for (size_t j=0; j<kx.size(); j++)
                ofile << windows[zz][i][j] << " ";
            ofile << endl;
        }

        ofile.close();
    }

    kx.clear();
    dky.clear();
    zvals.clear();
    windows.clear();
}

/*
void T2_approx::generate_k2int_approx_stack(int nk, int ndk, int ndz, string foldername)
{
    if (foldername == "-1")
        foldername = int_var.k2int_approx_stack_fname;

    load_WT_approx_spline();
    load_WT_approx_stack();

    vector<double> kx(nk);
    vector<double> ky(ndk);
    vector<double> zvals(ndz+1);

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &ky[0], ky.size(), 1, 0);
    init_xarr(int_var.WT_zmin, int_var.WT_zmax, &zvals[0], zvals.size(), 1, 0);

    for (size_t zz=1; zz<zvals.size(); zz++)
    {
        int_var.zmin = zvals[zz-1];
        int_var.zmax = zvals[zz];
        vector<vector<double>> k2int(ky.size());
        for (size_t i=0; i<ky.size(); i++)
        {
            int_var.k1 = ky[i];
            vector<double> tmp(kx.size());
            for (size_t j=0; j<kx.size(); j++)
            {
                int_var.k3 = kx[j];
                tmp[j] = k2_approx_integral();
            }
            k2int[i] = tmp;
            tmp.clear();
            cout << 100.0*(zz+1)/zvals.size() << "%; "
                 << 100.0*(i+1)/ky.size() << "%"
                 << endl;
        }

        ofstream ofile;
        string fname = foldername + "interpolation_slice_" + to_string(zz) + ".dat";
        ofile.open(fname.c_str());
        if(!ofile) throw_error("T2_approx::generate_WT_stack_approx", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << kx.size() << " " << ky.size() << " "
              << zvals[zz-1] << " "
              << zvals[zz]
              << endl;

        for (size_t i=0; i<kx.size(); i++)
            ofile << kx[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
            ofile << ky[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
        {
            for (size_t j=0; j<kx.size(); j++)
                ofile << k2int[i][j] << " ";
            ofile << endl;
        }

        ofile.close();
        k2int.clear();
    }

    kx.clear();
    ky.clear();
    zvals.clear();
}

void T2_approx::generate_k2int_full_stack(int nk, int ndk, int ndz, string foldername)
{
    if (foldername == "-1")
        foldername = int_var.k2int_full_stack_fname;

    load_WT_full_spline();
    load_WT_full_stack();

    vector<double> kx(nk);
    vector<double> ky(ndk);
    vector<double> zvals(ndz+1);

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &ky[0], ky.size(), 1, 0);
    init_xarr(int_var.WT_zmin, int_var.WT_zmax, &zvals[0], zvals.size(), 1, 0);

    for (size_t zz=1; zz<zvals.size(); zz++)
    {
        int_var.zmin = zvals[zz-1];
        int_var.zmax = zvals[zz];
        vector<vector<double>> k2int(ky.size());
        for (size_t i=0; i<ky.size(); i++)
        {
            int_var.k1 = ky[i];
            vector<double> tmp(kx.size());
            for (size_t j=0; j<kx.size(); j++)
            {
                int_var.k3 = kx[j];
                tmp[j] = k2_approx_integral();
            }
            k2int[i] = tmp;
            tmp.clear();
            cout << 100.0*(zz+1)/zvals.size() << "%; "
                 << 100.0*(i+1)/ky.size() << "%"
                 << endl;
        }

        ofstream ofile;
        string fname = foldername + "interpolation_slice_" + to_string(zz) + ".dat";
        ofile.open(fname.c_str());
        if(!ofile) throw_error("T2_approx::generate_WT_stack_approx", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << kx.size() << " " << ky.size() << " "
              << zvals[zz-1] << " "
              << zvals[zz]
              << endl;

        for (size_t i=0; i<kx.size(); i++)
            ofile << kx[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
            ofile << ky[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
        {
            for (size_t j=0; j<kx.size(); j++)
                ofile << k2int[i][j] << " ";
            ofile << endl;
        }

        ofile.close();
        k2int.clear();
    }

    kx.clear();
    ky.clear();
    zvals.clear();
}
*/

void T2_approx::generate_k2int_approx_stack(int nk, int ndk, string foldername)
{
    if (foldername == "-1")
        foldername = int_var.k2int_approx_stack_fname;

    load_WT_approx_stack();

    if (generated_WT_approx_slice)
    {
        delete WT_approx_slice;
        generated_WT_approx_slice = false;
    }

    vector<double> kx(nk);
    vector<double> ky(ndk);

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &ky[0], ky.size(), 1, 0);

    int_var.zmin = int_var.WT_zmin;
    int_var.zmax = int_var.WT_zmax;

    for (size_t zz=0; zz<WT_approx_stack->stack.size(); zz++)
    {
        WT_approx_slice = WT_approx_stack->stack[zz];

        vector<vector<double>> k2int(ky.size());
        for (size_t i=0; i<ky.size(); i++)
        {
            int_var.k1 = ky[i];
            vector<double> tmp(kx.size());
            for (size_t j=0; j<kx.size(); j++)
            {
                int_var.k3 = kx[j];
                tmp[j] = k2_approx_integral();
            }
            k2int[i] = tmp;
            tmp.clear();
            cout << 100.0*(zz+1)/WT_approx_stack->stack.size() << "%; "
                 << 100.0*(i+1)/ky.size() << "%"
                 << endl;
        }

        ofstream ofile;
        string fname = foldername + "interpolation_slice_" + to_string(zz) + ".dat";
        ofile.open(fname.c_str());
        if(!ofile) throw_error("T2_approx::generate_WT_stack_approx", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << kx.size() << " " << ky.size() << " "
              << WT_approx_slice->z_min << " "
              << WT_approx_slice->z_max
              << endl;

        for (size_t i=0; i<kx.size(); i++)
            ofile << kx[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
            ofile << ky[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
        {
            for (size_t j=0; j<kx.size(); j++)
                ofile << k2int[i][j] << " ";
            ofile << endl;
        }

        ofile.close();
        k2int.clear();
    }

    kx.clear();
    ky.clear();
}

void T2_approx::generate_k2int_full_stack(int nk, int ndk, string foldername)
{
    if (foldername == "-1")
        foldername = int_var.k2int_full_stack_fname;

    load_WT_full_stack();

    if (generated_WT_full_slice)
    {
        delete WT_full_slice;
        generated_WT_full_slice = false;
    }

    vector<double> kx(nk);
    vector<double> ky(ndk);

    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &kx[0],  kx.size(),  1, 0);
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &ky[0], ky.size(), 1, 0);

    int_var.zmin = int_var.WT_zmin;
    int_var.zmax = int_var.WT_zmax;

    for (size_t zz=0; zz<WT_full_stack->stack.size(); zz++)
    {
        WT_full_slice = WT_full_stack->stack[zz];

        vector<vector<double>> k2int(ky.size());
        for (size_t i=0; i<ky.size(); i++)
        {
            int_var.k1 = ky[i];
            vector<double> tmp(kx.size());
            for (size_t j=0; j<kx.size(); j++)
            {
                int_var.k3 = kx[j];
                tmp[j] = k2_full_integral();
            }
            k2int[i] = tmp;
            tmp.clear();
            cout << 100.0*(zz+1)/WT_full_stack->stack.size() << "%; "
                 << 100.0*(i+1)/ky.size() << "%"
                 << endl;
        }

        ofstream ofile;
        string fname = foldername + "interpolation_slice_" + to_string(zz) + ".dat";
        ofile.open(fname.c_str());
        if(!ofile) throw_error("T2_approx::generate_WT_stack_approx", "Unable to open output file " + fname, 1);
        ofile.precision(16);

        ofile << kx.size() << " " << ky.size() << " "
              << WT_full_slice->z_min << " "
              << WT_full_slice->z_max
              << endl;

        for (size_t i=0; i<kx.size(); i++)
            ofile << kx[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
            ofile << ky[i] << " ";
        ofile << endl;

        for (size_t i=0; i<ky.size(); i++)
        {
            for (size_t j=0; j<kx.size(); j++)
                ofile << k2int[i][j] << " ";
            ofile << endl;
        }

        ofile.close();
        k2int.clear();
    }

    kx.clear();
    ky.clear();
}

//============================================================================//
// Spline+Stack Loaders
void T2_approx::load_WT_approx_spline(string fname, bool force)
{
    if (generated_WT_approx_slice && !force) return;

    if (generated_WT_approx_slice)
        delete WT_approx_slice;

    generated_WT_approx_slice = true;
    if (fname == "-1")
        fname = int_var.WT_approx_slice_fname;
    WT_approx_slice = new WT_slice(fname);
}

void T2_approx::load_WT_approx_stack(string fname, bool force)
{
    if (generated_WT_approx_stack && !force) return;

    if (generated_WT_approx_stack && force)
        delete WT_approx_stack;

    generated_WT_approx_stack = true;
    if (fname == "-1")
        fname = int_var.WT_approx_stack_fname;
    WT_approx_stack = new interpolation_stack<WT_slice>(fname);
}

void T2_approx::load_WT_full_spline(string fname, bool force)
{
    if (generated_WT_full_slice && !force) return;

    if (generated_WT_full_slice)
        delete WT_full_slice;

    generated_WT_full_slice = true;
    if (fname == "-1")
        fname = int_var.WT_full_slice_fname;
    WT_full_slice = new WT_slice(fname);
}

void T2_approx::load_WT_full_stack(string fname, bool force)
{
    if (generated_WT_full_stack && !force) return;

    if (generated_WT_full_stack && force)
        delete WT_full_stack;

    generated_WT_full_stack = true;
    if (fname == "-1")
        fname = int_var.WT_full_stack_fname;
    WT_full_stack = new interpolation_stack<WT_slice>(fname);
}

void T2_approx::load_k2int_approx_spline(string fname, bool force)
{
    if (generated_k2int_approx_slice && !force) return;

    if (generated_k2int_approx_slice && force)
        delete k2int_approx_slice;

    generated_k2int_approx_slice = true;

    if (fname == "-1")
        fname = int_var.k2int_approx_slice_fname;

    k2int_approx_slice = new k2int_slice(fname);
}

void T2_approx::load_k2int_approx_stack(string fname, bool force)
{
    if (generated_k2int_approx_stack && !force) return;

    if (generated_k2int_approx_stack && force)
        delete k2int_approx_stack;

    generated_k2int_approx_stack = true;
    if (fname == "-1")
        fname = int_var.k2int_approx_stack_fname;
    k2int_approx_stack = new interpolation_stack<k2int_slice>(fname);
}

void T2_approx::load_k2int_full_spline(string fname, bool force)
{
    if (generated_k2int_full_slice && !force) return;

    if (generated_k2int_full_slice && force)
        delete k2int_full_slice;

    generated_k2int_full_slice = true;

    if (fname == "-1")
        fname = int_var.k2int_full_slice_fname;

    k2int_full_slice = new k2int_slice(fname);
}

void T2_approx::load_k2int_full_stack(string fname, bool force)
{
    if (generated_k2int_full_stack && !force) return;

    if (generated_k2int_full_stack && force)
        delete k2int_full_stack;

    generated_k2int_full_stack = true;
    if (fname == "-1")
        fname = int_var.k2int_full_stack_fname;
    k2int_full_stack = new interpolation_stack<k2int_slice>(fname);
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

double T2_approx::WT_approx_spl(double k1, double k2)
{
    if (int_var.zmin <= int_var.WT_zmin && int_var.zmax >= int_var.WT_zmax)
        return WT_approx_slice->eval(k1, k2);

    return WT_approx_stack->eval(k1, k2, int_var.zmin, int_var.zmax);
}

double T2_approx::WT_full_spl(double k1, double k2)
{
    if (int_var.zmin <= int_var.WT_zmin && int_var.zmax >= int_var.WT_zmax)
        return WT_full_slice->eval(k1, k2);

    return WT_full_stack->eval(k1, k2, int_var.zmin, int_var.zmax);
}

double T2_approx::k2int_approx_spl(double k, double k1)
{
    if (int_var.zmin <= int_var.WT_zmin && int_var.zmax >= int_var.WT_zmax)
        return k2int_approx_slice->eval(k, k1);

    return k2int_approx_stack->eval(k, k1, int_var.zmin, int_var.zmax);
}

double T2_approx::k2int_full_spl(double k, double k1)
{
    if (int_var.zmin <= int_var.WT_zmin && int_var.zmax >= int_var.WT_zmax)
        return k2int_full_slice->eval(k, k1);

    return k2int_full_stack->eval(k, k1, int_var.zmin, int_var.zmax);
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

double T2_approx::theta_2_slow(double k, double z)
{
    double f_nu_0 = (cosm_ptr->Get_O_rel()-cosm_ptr->Get_O_g())/cosm_ptr->Get_O_rel();
    double D = 1.0/(1.0+4.0/15.0*f_nu_0);
    //double rs = eta_spl(z)/pow(3.0, 0.5);
    double rs = rs_spl(z);
    return 8.0/15.0*(1.0+z)*k*D*const_cl/const_Mpc/cosm_ptr->dtau_C_dz(z)/cosm_ptr->dz_dt(z)/pow(3.0, 0.5)*sin(k*rs)*exp(-pow(k/kD_spl(z), 2.0));
}

double T2_approx::theta2_2(double k1, double k2, double z)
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

        return fac*obj->G_T(z)*obj->theta2_2(k1, k2, z)*z;
    };

    rval = 0.0;
    Integrate_using_Chebyshev(log(zl), log(zh), -int_var.int_power, 1.0, 1.0, integrand, this, &neval, &rval);
    return rval;
}

double T2_approx::k2_approx_integral()
{
    auto integrand_k2 = [](double logk, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double k1 = obj->int_var.k1;
        double k2 = exp(logk);
        double k3 = obj->int_var.k3;

        obj->int_var.k2 = k2;

        double fac = k1*k1/(k2*k3);

        return fac*pow(obj->WT_approx_spl(k1, k2), 2.0);
    };

    double k1 = int_var.k1;
    double k3 = int_var.k3;
    double kmin=fabs(k1-k3), kmax=k1+k3;

    if (kmin == 0) return 0.0;

    double rval = 0.0;
    int neval = 0;
    Integrate_using_Chebyshev(log(kmin), log(kmax), -int_var.int_power, 1.0, 1.0, integrand_k2, this, &neval, &rval);
    return 0.5*rval;
}

double T2_approx::k2_full_integral()
{
    auto integrand_k2 = [](double logk, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double k1 = obj->int_var.k1;
        double k2 = exp(logk);
        double k3 = obj->int_var.k3;

        obj->int_var.k2 = k2;

        double fac = k1*k1/(k2*k3);

        return fac*pow(obj->WT_full_spl(k1, k2), 2.0);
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

double T2_approx::P_T_approx(double k)
{
    load_k2int_approx_stack();

    int_var.k3 = k;

    auto integrand_k1 = [](double logk, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double k1 = exp(logk);
        obj->int_var.k1 = k1;

        return obj->k2int_approx_spl(obj->int_var.k3, k1)/(k1*k1*k1);
    };

    return 4.0*PI*PI*patterson_in_regs(log(int_var.WT_kmin), log(int_var.WT_kmax), 1.0e-5, 1.0e-200, integrand_k1, this, 200, 0);
}

double T2_approx::P_T_full(double k)
{
    load_k2int_full_stack();

    int_var.k3 = k;

    auto integrand_k1 = [](double logk, void *pars)
    {
        T2_approx *obj = (T2_approx *)pars;

        double k1 = exp(logk);
        obj->int_var.k1 = k1;

        return obj->k2int_full_spl(obj->int_var.k3, k1)/(k1*k1*k1);
    };

    return 4.0*PI*PI*patterson_in_regs(log(int_var.WT_kmin), log(int_var.WT_kmax), 1.0e-5, 1.0e-200, integrand_k1, this, 200, 0);
}

//============================================================================//
// Output functions
void T2_approx::debug_output(string name)
{
    load_WT_approx_spline();

    ofstream ofile;
    string fname = params->path + name + params->addname;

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
              << " " << theta_2_slow(k_eval, z_eval)
              << " " << sol_data[i].get_Theta(2)
              << endl;
    }

    sol_data.clear();
    ofile.close();
    return;
}

void T2_approx::spline_validation(string name)
{
    load_WT_approx_spline();
    load_WT_approx_stack();

    ofstream ofile;
    string fname = params->path + name + params->addname;

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::spline_validation", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = 10;
    vector<double> zvec(n_eval);
    vector<double> k1vec(n_eval);
    vector<double> dkvec(n_eval);
    init_xarr(int_var.WT_zmin, int_var.WT_zmax*0.1, &zvec[0], n_eval, 1, 0);
    init_xarr(int_var.WT_kmin, int_var.WT_kmax, &k1vec[0], n_eval, 1, 0);
    init_xarr(int_var.WT_dkmin, int_var.WT_dkmax, &dkvec[0], n_eval, 1, 0);

    ofile << "# k"
          << " " << "dk"
          << " " << "zmax"
          << " " << "WT_full"
          << " " << "WT_spl"
          << " " << "\\Delta"
          << " " << "\\%"
          << endl;
    for (size_t i=0; i<n_eval*n_eval*n_eval; i++)
    {
        size_t k1i, dki, zi;
        double k1, dk, z, full_calc, spl_calc, diff, perc;

        k1i = i / (n_eval*n_eval);
        dki = (i / n_eval) % n_eval;
        zi = i % n_eval;

        k1 = k1vec[k1i];
        dk = dkvec[dki];
        z = zvec[zi];

        int_var.zmin = z;
        int_var.zmax = int_var.WT_zmax;
        full_calc = window_T_approx(k1, k1+dk*k1, int_var.zmin, int_var.zmax);
        spl_calc = WT_approx_spl(k1, k1+dk*k1);

        diff = abs(full_calc - spl_calc);
        perc = 0.0;
        if (diff > 1e-10)
            perc = 100.0*diff/full_calc;

        ofile << k1
              << " " << dk
              << " " << z
              << " " << full_calc
              << " " << spl_calc
              << " " << diff
              << " " << perc
              << endl;

        cout << 100.0*i/n_eval/n_eval/n_eval << "%" << endl;
    }

    ofile.close();
    return;
}

void T2_approx::PT_output(string name)
{
    load_WT_approx_spline();
    load_WT_approx_stack();
    load_WT_full_spline();
    load_WT_full_stack();

    ofstream ofile;
    string fname = params->path + name + params->addname;

    ofile.open(fname.c_str());
    if(!ofile) throw_error("T2_approx::PT_output", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    size_t n_eval = params->kpts;
    vector<double> kvec(n_eval);
    vector<double> zmins{1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8};
    vector<vector<double>> rval(zmins.size()-1);
    init_xarr(params->kmin, params->kmax, &kvec[0], n_eval, 1, 0);

    for (size_t i=1; i<zmins.size(); i++)
    {
        int_var.zmin = zmins[i-1];
        int_var.zmax = zmins[i];
        for (size_t j=0; j<kvec.size(); j++)
        {
            rval[i-1].push_back(P_T_approx(kvec[j]));
            cout << 100.0*(i-1)/(zmins.size()-1) << "%; "
                 << 100.0*(j+1)/kvec.size() << "%"
                 << endl;
        }
    }

    ofile << "# k\\,\\,[{\\rm\\,Mpc}^{-1}]"
          << " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^4-10^5"
          << " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^5-10^6"
          << " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^6-10^7"
          << " " << "\\mathcal{P}^{(2)}_T(k)\\,\\,z=10^7-10^8"
          << endl;

    for (size_t i=0; i<kvec.size(); i++)
    {
        double k_eval = kvec[i];
        ofile << k_eval;
        for (size_t j=0; j<rval.size(); j++)
            ofile << " " << rval[j][i];
        ofile << endl;
    }

    ofile.close();
    return;
}
