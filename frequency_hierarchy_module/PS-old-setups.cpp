// Authors: Tom Kite and Jens Chluba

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

    vector<int> all_ells = FH_bessel::ell_generator();
    vector<double> kvals = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_LOS_settings::k_chebyshev_power);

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
        
        double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power);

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
                    integrand_samples[i] = j00_vals[kk][i]*FH_bessel::j_ell_00(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1, 0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j10_vals[kk][i]*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1, 0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j20_vals[kk][i]*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1, 0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j22_vals[kk][i]*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1, 0);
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

    string fname{ path + "power_spectra" + params->addname };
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
                                                    FH_LOS_settings::k_chebyshev_power,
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
    vector<double> k_dense = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_LOS_settings::k_chebyshev_power);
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
        double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power);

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
                    integrand_samples[i] = j00_spline[i](lk)*FH_bessel::j_ell_00(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j10_spline[i](lk)*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j20_spline[i](lk)*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = j22_spline[i](lk)*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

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
                    double nS     = params->SPDE_pars.def_PDE_vars.nS;
                    double n_run  = params->SPDE_pars.def_PDE_vars.nrun;
                    double k0_Mpc = params->SPDE_pars.def_PDE_vars.k0;
                    double k_k0   = k_dense[kk]/k0_Mpc;
                    double Pk = 2.0*PI*PI*pow(k_dense[kk], -3.0)*A_zeta*pow(k_k0, nS-1.0+0.5*n_run*log(k_k0));

                    vals.push_back(2.0/PI*pow(k_dense[kk], 2.0)*Pk*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }

                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p; return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(params->FH.kmin, params->FH.kmax,
                                                    FH_LOS_settings::k_chebyshev_power,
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
    vector<double> k_dense = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_LOS_settings::k_chebyshev_power);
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
        double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power);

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
                    integrand_samples[i] = local_j00_spline(log(eta_samples[i]))*FH_bessel::j_ell_00(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j10_spline(log(eta_samples[i]))*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j20_spline(log(eta_samples[i]))*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j22_spline(log(eta_samples[i]))*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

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
                                                    FH_LOS_settings::k_chebyshev_power,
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
    
    vector<double> k_dense = get_chebyshev_spacing(params->FH.kmin, params->FH.kmax, FH_LOS_settings::k_chebyshev_power);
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
    double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
    double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
    double eta0    = cosm->eta(0.0)/const_Mpc;
    vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power);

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
                {
                    integrand_samples[i] = local_j00_spline(log(eta_samples[i]))*FH_bessel::j_ell_00(ell, kmpc*(eta0-eta_samples[i]));
                    integrand_samples[i]+= local_j10_spline(log(eta_samples[i]))*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                    integrand_samples[i]+= local_j20_spline(log(eta_samples[i]))*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                    integrand_samples[i]+= local_j22_spline(log(eta_samples[i]))*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                }
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);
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

    string fname{ path + "power_spectra" + label + params->addname};
    ofstream ofile{ fname.c_str() };
    if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile  << left << setw(14) << setprecision(8) << "#ell" << " ";

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);
    vector<double> XY_ell_data(*std::max_element(all_ells.begin(), all_ells.end())+1);
    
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

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(i, j, requests, k_dense, all_ells, XY_ell_data, params, cosm)
#endif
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
                                                    FH_LOS_settings::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_data[ell]=muK2*ell*(ell+1)/2.0/PI*C_TT_ell;
            }
#ifdef OPENMP_ACTIVATED
#pragma omp barrier
#endif
            
            // copy data over
            for (int ell : all_ells)
                XY_ell_results[file_counter].push_back(XY_ell_data[ell]);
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
        double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
        double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
        double eta0    = cosm->eta(0.0)/const_Mpc;
        vector<double> eta_samples = get_chebyshev_spacing(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power);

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
                    integrand_samples[i] = local_j00_spline(log(eta_samples[i]))*FH_bessel::j_ell_00(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j10_spline(log(eta_samples[i]))*FH_bessel::j_ell_10(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j20_spline(log(eta_samples[i]))*FH_bessel::j_ell_20(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

                for (size_t i=0; i<eta_samples.size(); ++i)
                    integrand_samples[i] = local_j22_spline(log(eta_samples[i]))*FH_bessel::j_ell_22(ell, kmpc*(eta0-eta_samples[i]));
                sample_index = 0;
                data[ell][kk] += chebyshev_in_regs(eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power, integrand, &samples, 1,  0);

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
