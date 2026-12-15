//======================================================================================================
// Author: Tom Kite (April 2022) and JC (2023-)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//======================================================================================================



//======================================================================================================
//
// build all 2D splines for all requests
//
//======================================================================================================
void build_2D_splines_for_request(int source_spl_neta,
                                  double eta_min, double eta_max,
                                  vector<FH_LOS_mediator*> &LOS,
                                  PS_request &request,
                                  bspline_2D* &j00_spline,
                                  bspline_2D* &j10_spline,
                                  bspline_2D* &j20_spline,
                                  bspline_2D* &j22_spline)
{
    cout << " Building sources for request " << PS_request_to_string(request) << flush;
    
    int nk=LOS.size();
    
    // eta setup the same for all k values
    vector<double> lkvec, letavec;
    init_xarr(log(eta_min), log(eta_max), letavec, source_spl_neta, 0, 0);
    
    vector<vector<double>> j00_vals(nk), j10_vals(nk), j20_vals(nk), j22_vals(nk);
    
    for (int ik=0; ik<nk; ++ik)
    {
        LOS[ik]->build_interps(request);
        lkvec.push_back(log(LOS[ik]->get_k_Mpc()));
        
        for (int ie=0; ie<source_spl_neta; ++ie)
        {
            double etav = exp(letavec[ie]);
            
            j00_vals[ik].push_back(LOS[ik]->get_j00_source(etav));
            j10_vals[ik].push_back(LOS[ik]->get_j10_source(etav));
            j20_vals[ik].push_back(LOS[ik]->get_j20_source(etav));
            j22_vals[ik].push_back(LOS[ik]->get_j22_source(etav));
        }
    }
    
    j00_spline=new bspline_2D(j00_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
    j10_spline=new bspline_2D(j10_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
    j20_spline=new bspline_2D(j20_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
    j22_spline=new bspline_2D(j22_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);

    cout << " --> Done" << endl;

    return;
}

//======================================================================================================
// tensor setup
//======================================================================================================
void build_2D_splines_for_request_tensor(int source_spl_neta,
                                         double eta_min, double eta_max,
                                         vector<FH_LOS_mediator*> &LOS,
                                         PS_request &request,
                                         bspline_2D* &j22_spline,
                                         bspline_2D* &e2_spline,
                                         bspline_2D* &b2_spline)
{
    if(request != T && request != E && request != B)
    {
        cout << " Not a tensor request! Returning to main program... " << endl;
        return;
    }
    
    cout << " Building sources for request " << PS_request_to_string(request) << flush;
    
    int nk=LOS.size();
    
    // eta setup the same for all k values
    vector<double> lkvec, letavec;
    init_xarr(log(eta_min), log(eta_max), letavec, source_spl_neta, 0, 0);
    
    vector<vector<double>> j22_vals(nk), e2_vals(nk), b2_vals(nk);

    for (int ik=0; ik<nk; ++ik)
    {
        LOS[ik]->build_interps(request);
        lkvec.push_back(log(LOS[ik]->get_k_Mpc()));
        
        for (int ie=0; ie<source_spl_neta; ++ie)
        {
            double etav = exp(letavec[ie]);
            
            j22_vals[ik].push_back(LOS[ik]->get_j22_source(etav));
            e2_vals [ik].push_back(LOS[ik]->get_e2_source (etav));
            b2_vals [ik].push_back(LOS[ik]->get_b2_source (etav));
        }
    }
    
    j22_spline=new bspline_2D(j22_vals, lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
    e2_spline =new bspline_2D(e2_vals , lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);
    b2_spline =new bspline_2D(b2_vals , lkvec[0], lkvec[1]-lkvec[0], letavec[0], letavec[1]-letavec[0]);

    cout << " --> Done" << endl;

    return;
}

//======================================================================================================
//
// integral over eta using bspline
//
//======================================================================================================
struct Int_d2Idkdeta_bspl_data
{
    int ell;
    double k, eta0;
    bool do_tensor{0};
    PS_request req;
    bspline j00, j10, j20, j22;
    bspline e2, b2;
};

double Int_d2Idkdeta_bspl(double leta, void *p)
{
    Int_d2Idkdeta_bspl_data &d=*(Int_d2Idkdeta_bspl_data *)p;
    
    double eta=exp(leta), k=d.k;
    
    double S_j00=d.j00(leta);
    double S_j10=d.j10(leta);
    double S_j20=d.j20(leta);
    double S_j22=d.j22(leta);

    double j00= (S_j00!=0.0 ? FH_bessel::j_ell_00(d.ell, k*(d.eta0-eta)) : 0.0);
    double j10= (S_j10!=0.0 ? FH_bessel::j_ell_10(d.ell, k*(d.eta0-eta)) : 0.0);
    double j20= (S_j20!=0.0 ? FH_bessel::j_ell_20(d.ell, k*(d.eta0-eta)) : 0.0);
    double j22= (S_j22!=0.0 ? FH_bessel::j_ell_22(d.ell, k*(d.eta0-eta)) : 0.0);

    double S =S_j00*j00 + S_j10*j10 + S_j20*j20 + S_j22*j22;

    return eta*S;
}

double Int_d2Idkdeta_bspl_tensor(double leta, void *p)
{
    Int_d2Idkdeta_bspl_data &d=*(Int_d2Idkdeta_bspl_data *)p;
    
    double eta=exp(leta), k=d.k;
    
    double S_j22=d.j22(leta);
    double S_e2 =d.e2 (leta);
    double S_b2 =d.b2 (leta);

    double j22= (S_j22!=0.0 ? FH_bessel::j_ell_22(d.ell, k*(d.eta0-eta)) : 0.0);
    double e2 = (S_e2 !=0.0 ? FH_bessel::e_ell_2 (d.ell, k*(d.eta0-eta)) : 0.0);
    double b2 = (S_b2 !=0.0 ? FH_bessel::b_ell_2 (d.ell, k*(d.eta0-eta)) : 0.0);

    double S = S_j22*j22 + S_e2*e2 + S_b2*b2;

    return eta*S;
}

double Integrate_eta(Int_d2Idkdeta_bspl_data &d,
                     double eta_min, double eta_max, int pmax)
{
    double leta_min=log(eta_min), leta_max=log(eta_max);
    double epsrel=5.0e-4, epsabs=1.0e-25;
    int neval=0;
    double r=0.0;

    double (*func)(double, void*) = (d.do_tensor ? Int_d2Idkdeta_bspl_tensor : Int_d2Idkdeta_bspl);
    Integrate_using_Chebyshev(leta_min, leta_max, pmax, -epsrel, epsabs, func, &d, &neval, &r);
    
    return r;
}

//======================================================================================================
//
// output of integral over eta
//
//======================================================================================================
struct Int_d2Idkdeta_data
{
    int ell;
    double eta0;
    bool do_tensor{0};
    FH_LOS_mediator* LOS;
};

double Int_d2Idkdeta(double leta, void *p)
{
    Int_d2Idkdeta_data &d=*(Int_d2Idkdeta_data *)p;

    double eta=exp(leta);
    double k=d.LOS->get_k_Mpc();

    double S_j00=d.LOS->get_j00_source(eta);
    double S_j10=d.LOS->get_j10_source(eta);
    double S_j20=d.LOS->get_j20_source(eta);
    double S_j22=d.LOS->get_j22_source(eta);

    double j00= (S_j00!=0.0 ? FH_bessel::j_ell_00(d.ell, k*(d.eta0-eta)) : 0.0);
    double j10= (S_j10!=0.0 ? FH_bessel::j_ell_10(d.ell, k*(d.eta0-eta)) : 0.0);
    double j20= (S_j20!=0.0 ? FH_bessel::j_ell_20(d.ell, k*(d.eta0-eta)) : 0.0);
    double j22= (S_j22!=0.0 ? FH_bessel::j_ell_22(d.ell, k*(d.eta0-eta)) : 0.0);

    double S =S_j00*j00 + S_j10*j10 + S_j20*j20 + S_j22*j22;

    return S;
}

double Int_d2Idkdeta_tensor(double leta, void *p)
{
    Int_d2Idkdeta_data &d=*(Int_d2Idkdeta_data *)p;

    double eta=exp(leta);
    double k=d.LOS->get_k_Mpc();

    double S_j22=d.LOS->get_j22_source(eta);
    double S_e2 =d.LOS->get_e2_source (eta);
    double S_b2 =d.LOS->get_b2_source (eta);

    double j22= (S_j22!=0.0 ? FH_bessel::j_ell_22(d.ell, k*(d.eta0-eta)) : 0.0);
    double e2 = (S_e2 !=0.0 ? FH_bessel::e_ell_2 (d.ell, k*(d.eta0-eta)) : 0.0);
    double b2 = (S_b2 !=0.0 ? FH_bessel::b_ell_2 (d.ell, k*(d.eta0-eta)) : 0.0);

    double S = S_j22*j22 + S_e2*e2 + S_b2*b2;

    return S;
}

double Integrate_eta(int ell, double eta0, double eta_min, double eta_max, FH_LOS_mediator* LOS, bool do_tensor=0)
{
    // here all eta and k are in units of Mpc and Mpc^-1
    Int_d2Idkdeta_data d;
    d.ell=ell;
    d.eta0=eta0;
    d.LOS=LOS;
    d.do_tensor=do_tensor;

    double leta_min=log(eta_min);
    double leta_max=log(eta_max);
    double epsrel=1.0e-4, epsabs=1.0e-10;
    int neval=0;
    double r=0.0;

    double (*func)(double, void*) = (d.do_tensor ? Int_d2Idkdeta_tensor : Int_d2Idkdeta);
    Integrate_using_Chebyshev(leta_min, leta_max, epsrel, epsabs, func, &d, &neval, &r);

    return r;
}

//======================================================================================================
void output_Integral_eta(double eta0, double eta_min, double eta_max, vector<int> &all_ells,
                         vector<FH_LOS_mediator*> &LOS, const PS_request &request,
                         string filename)
{
    cout << " Output of eta integral " << PS_request_to_string(request) << flush;

    ofstream ofile(filename.c_str());
    ofile.precision(8);

    for (int ik=0; ik<(int)LOS.size(); ik++)
    {
        LOS[ik]->build_interps(request);
        double k=LOS[ik]->get_k_Mpc();
        //cout << ik << " " << k << endl;

        ofile << k << " ";

        for (int ell : all_ells)
            ofile << Integrate_eta(ell, eta0, eta_min, eta_max, LOS[ik]) << " ";

        ofile << endl;
    }

    ofile.close();

    cout << " --> Done " << endl;
}

//======================================================================================================
//
// output for one eta slice
//
//======================================================================================================
void output_Sources(double eta0, double eta, vector<int> &all_ells,
                    vector<FH_LOS_mediator*> &LOS, const PS_request &request,
                    string filename)
{
    cout << " Output of sources " << PS_request_to_string(request) << flush;

    ofstream ofile(filename.c_str());
    ofile.precision(8);

    for (int ik=0; ik<(int)LOS.size(); ik++)
    {
        LOS[ik]->build_interps(request);
        double k=LOS[ik]->get_k_Mpc();
        //cout << ik << " " << k << endl;

        ofile << k << " ";
        
        double S_j00=LOS[ik]->get_j00_source(eta);
        double S_j10=LOS[ik]->get_j10_source(eta);
        double S_j20=LOS[ik]->get_j20_source(eta);
        double S_j22=LOS[ik]->get_j22_source(eta);

        ofile << S_j00 + S_j10 + S_j20 + S_j22 << " ";

        for (int ell : all_ells)
        {
            double S =S_j00*FH_bessel::j_ell_00(ell, k*(eta0-eta))
                    + S_j10*FH_bessel::j_ell_10(ell, k*(eta0-eta))
                    + S_j20*FH_bessel::j_ell_20(ell, k*(eta0-eta))
                    + S_j22*FH_bessel::j_ell_22(ell, k*(eta0-eta));
            //cout << k << " " << eta << " " << ell << " " << S << endl;
            
            ofile << S << " ";
        }
        
        ofile << endl;
    }
    
    ofile.close();
    
    cout << " --> Done " << endl;
}

//======================================================================================================
//
// initial power spectrum
//
//======================================================================================================
// TODO: replace with PS_model in FH setup to make things uniform [JC: July 2026]
struct PS_data{ double A_zeta{2.2e-9}, nS{0.96}, n_run{0.0}, k0{0.05}, r{0.0}, nT{0.0}; };

double evaluate_Pk_cal(double k, const PS_data &d) // k^3 Pk / (2*Pi^2)
{
    double k_k0 = k/d.k0;
    return d.A_zeta*pow(k_k0, d.nS-1.0+0.5*d.n_run*log(k_k0));
}

double evaluate_Pk_cal_T(double k, const PS_data &d) // k^3 Pk / (2*Pi^2)
{
    double k_k0 = k/d.k0;
    return d.A_zeta*d.r*pow(k_k0, d.nT) * 2.0; // 2 for each polarization of h = 1
}

//======================================================================================================
//
// Power spectrum setup routine with interpolation
//
//======================================================================================================
void FH_power_spectrum_macro_TK_mod(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=create_path(params);
    string label=set_file_label(params);

    //========================================================================//
    cout << endl << "Initialising Bessel cache [modified TK setup]" << endl;
    
    bessel_cache::get_instance().initialise();
    vector<int> all_ells = FH_bessel::ell_generator();

    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;
    
    int source_spl_nk   = 300; // 500
    int source_spl_neta = 500; // 1000
    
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
    //unordered_map<int, vector<double>> r1_ell_k;
    //unordered_map<int, vector<double>> r2_ell_k;
    //unordered_map<int, vector<double>> r3_ell_k;
    //unordered_map<int, vector<double>> r4_ell_k;
    //unordered_map<int, vector<double>> r5_ell_k;
    
    for (int ell : all_ells)
    {
        vector<double> nulls(k_dense.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        //r1_ell_k[ell] = nulls;
        //r2_ell_k[ell] = nulls;
        //r3_ell_k[ell] = nulls;
        //r4_ell_k[ell] = nulls;
        //r5_ell_k[ell] = nulls;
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
    observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, params->FH.custom_outputs});

    //========================================================================//
    cout << "Running solvers" << endl;
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic, 1), \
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

    for (auto o : observers) delete o;
    observers.clear();
    
    for (FH_solver* s : solvers) delete s;
    solvers.clear();
    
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
    //if (LOS_mediator_objects[0]->has_variable(r1)) requests.push_back({r1, r1_ell_k});
    //if (LOS_mediator_objects[0]->has_variable(r2)) requests.push_back({r2, r2_ell_k});
    //if (LOS_mediator_objects[0]->has_variable(r3)) requests.push_back({r3, r3_ell_k});
    //if (LOS_mediator_objects[0]->has_variable(r4)) requests.push_back({r4, r4_ell_k});
    //if (LOS_mediator_objects[0]->has_variable(r5)) requests.push_back({r5, r5_ell_k});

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
        cout << "Performing bessel integrals" << endl;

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
        
        cout << endl << "Done with request " << PS_request_to_string(request) << endl << endl;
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

    //========================================================================//
    // the actual integral
    //========================================================================//
    PS_data PSd{params->FH.A0, params->FH.nS, params->FH.nrun, params->FH.k0, 0, 0};

    int file_counter = 0;
    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            file_counter++;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(i, j, requests, k_dense, all_ells, XY_ell_data, params, PSd, cosm)
#endif
            for (int ell : all_ells)
            {
                vector<double> vals;
                
//                ofstream ofile("./test_ell_"+int_to_string(ell)+".dat");
//                ofile.precision(8);
//                cout << " ell = " << ell << endl;
                
                for (size_t kk=0; kk<k_dense.size(); ++kk)
                {
                    double Pk_cal = evaluate_Pk_cal(k_dense[kk], PSd); // k^3 Pk / (2pi^2)

                    vals.push_back(4.0*PI/k_dense[kk]*Pk_cal*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                    
//                    ofile << k_dense[kk] << " " << vals.back() << endl;
                }

//                ofile.close();
                
                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p;
                                                                 return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(params->FH.kmin, params->FH.kmax,
                                                    FH_LOS_settings::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_data[ell]=muK2*ell*(ell+1)*C_TT_ell/TWOPI;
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
// Power spectrum setup routine with improvements
//
//======================================================================================================
FH_table FH_power_spectrum_macro_JC(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path;
    if(params->FH.state_file || params->FH.power_spectrum_file) path=create_path(params);
    string label=set_file_label(params);

    //========================================================================//
    cout << endl << "Initialising Bessel cache [JC setup]" << endl;
    
    bessel_cache::get_instance().initialise();
    vector<int> all_ells = FH_bessel::ell_generator();

    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;
    
    int logdens=50; // set how many points per decade [50-70 is recommended]

    // k-grid
    vector<double> lk_dense = get_chebyshev_spacing(log(params->FH.kmin), log(params->FH.kmax), FH_LOS_settings::k_chebyshev_power);

    vector<double> lkvec;
    double lkmin= *min_element(lk_dense.begin(), lk_dense.end());
    double lkmax= *max_element(lk_dense.begin(), lk_dense.end());
    double decades=log10(exp(lkmax-lkmin));
    int source_spl_nk = decades*logdens;
    
    init_xarr(lkmin, lkmax, lkvec, source_spl_nk, 0, 0);

    // eta-grid
    double eta0    = cosm->eta(0.0)/const_Mpc;
    double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
    double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
    double letamin=log(eta_min);
    double letamax=log(eta_max);
    decades=log10(exp(letamax-letamin));
    int source_spl_neta = decades*logdens*2;

    cout << " Using nk = " << source_spl_nk << " and neta = " << source_spl_neta << endl;
    
    unordered_map<int, vector<double>> T_ell_k;
    unordered_map<int, vector<double>> E_ell_k;
    unordered_map<int, vector<double>> mu_ell_k;
    unordered_map<int, vector<double>> y_ell_k;
    //unordered_map<int, vector<double>> r1_ell_k;
    //unordered_map<int, vector<double>> r2_ell_k;
    unordered_map<int, vector<double>> T_corr_ell_k;

    for (int ell : all_ells)
    {
        vector<double> nulls(lk_dense.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        T_corr_ell_k[ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        //r1_ell_k[ell] = nulls;
        //r2_ell_k[ell] = nulls;
    }
    
    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << flush << "\033[25G";
    
    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    for (size_t i=0; i<lkvec.size(); i++)
    {
        cout << " " << i << flush << "\033[0E" << "\033[25G";
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, exp(lkvec[i]))} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }
    
    cout << "\033[K" << " --> Done!" << endl << endl;
    //========================================================================//
    
    //========================================================================//
    // adding output of specific redshift info from one of the modes
    //========================================================================//
    vector<FH_Observer*> observers;
    if(params->FH.state_file)
        observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, params->FH.custom_outputs});

    //========================================================================//
    cout << "Running solvers" << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic, 1), \
shared(cout, params, lkvec, solvers)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%10 == 0) cout << " " << i+1 << "/" << lkvec.size() << flush << "\033[0E" << "\033[25G";

        if (exp(lkvec[i]) < 0.25) // TODO: implement better k-dependent zend setup
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.ze, params->FH.zpts);
    }

    for (auto o : observers) delete o;
    observers.clear();
    
    for (FH_solver* s : solvers) delete s;
    solvers.clear();
    
    cout << "\033[K" << " --> Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    if (LOS_mediator_objects[0]->has_variable(T) ) requests.push_back({T , T_ell_k });
    if (LOS_mediator_objects[0]->has_variable(E) ) requests.push_back({E , E_ell_k });
    if (LOS_mediator_objects[0]->has_variable(T_corr)) requests.push_back({T_corr, T_corr_ell_k});
    if (LOS_mediator_objects[0]->has_variable(mu)) requests.push_back({mu, mu_ell_k});
    if (LOS_mediator_objects[0]->has_variable(y) ) requests.push_back({y , y_ell_k });
    //if (LOS_mediator_objects[0]->has_variable(r1)) requests.push_back({r1, r1_ell_k});
    //if (LOS_mediator_objects[0]->has_variable(r2)) requests.push_back({r2, r2_ell_k});

    //========================================================================//
    // build all 2D splines for sources
    //========================================================================//
    int nr=requests.size();
    vector<bspline_2D*> j00_spline(nr), j10_spline(nr);
    vector<bspline_2D*> j20_spline(nr), j22_spline(nr);

    cout << "Building source splines" << endl;
    
    for(int ir=0; ir<nr; ir++)
    {
        build_2D_splines_for_request(source_spl_neta, eta_min, eta_max,
                                     LOS_mediator_objects, requests[ir].first,
                                     j00_spline[ir], j10_spline[ir],
                                     j20_spline[ir], j22_spline[ir]);
    }
    
    cout << "Done!" << endl << endl;

    //========================================================================//
    // for some checking
    //========================================================================//
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, T, "./IT.dat");
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, E, "./IE.dat");
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, mu, "./Imu.dat");

    //========================================================================//
    // loop over calculations
    //========================================================================//
    cout << "Performing bessel integrals "
         << "[n_k_max = " << pow(2.0, FH_LOS_settings::k_chebyshev_power) << " &"
         << " n_eta_max = " << pow(2.0, FH_LOS_settings::keta_chebyshev_power) << "]" << endl << endl;

    for(int ir=0; ir<nr; ir++)
    {
        cout << "Starting request: " << PS_request_to_string(requests[ir].first) << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, requests, ir, lk_dense, all_ells, eta_min, eta_max, eta0, j00_spline, j10_spline, j20_spline, j22_spline)
#endif
        for (size_t kk=0; kk<lk_dense.size(); ++kk)
        {
            if ((kk+1)%1024 == 0) cout << " " << kk+1 << "/" << lk_dense.size()+1 << flush << "\033[0E" << "\033[25G";

            Int_d2Idkdeta_bspl_data Id;
            Id.k=exp(lk_dense[kk]);
            Id.eta0=eta0;
            Id.j00 = j00_spline[ir]->get_spline_at_x(log(Id.k));
            Id.j10 = j10_spline[ir]->get_spline_at_x(log(Id.k));
            Id.j20 = j20_spline[ir]->get_spline_at_x(log(Id.k));
            Id.j22 = j22_spline[ir]->get_spline_at_x(log(Id.k));

            for (int ell : all_ells)
            {
                Id.ell=ell;
                requests[ir].second[ell][kk]=Integrate_eta(Id, eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power);
            }
        }
        
        cout << "\033[K" << " --> Done with request " << PS_request_to_string(requests[ir].first) << endl << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects)
        delete o;
    LOS_mediator_objects.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << flush;

    string fname{ path + "power_spectra" + label + params->addname};
    ofstream ofile;
    if(params->FH.power_spectrum_file)
    {
        ofile.open(fname.c_str());
        if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
        ofile << left << setw(14) << setprecision(8) << "#ell" << " ";
    }
    vector<string> table_header={"ell"};

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);
    vector<double> XY_ell_data(*std::max_element(all_ells.begin(), all_ells.end())+1);
    
    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            string col = PS_request_to_string(requests[i].first) + "_" + PS_request_to_string(requests[j].first);
            table_header.push_back(col);
            if(params->FH.power_spectrum_file) ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    }
    if(params->FH.power_spectrum_file) ofile << endl;

    for (int ell : all_ells)
        XY_ell_results[0].push_back(ell);

    //========================================================================//
    // the actual integral
    //========================================================================//
    PS_data PSd{params->FH.A0, params->FH.nS, params->FH.nrun, params->FH.k0, 0, 0};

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
                    double Pk_cal = evaluate_Pk_cal(exp(lk_dense[kk]), PSd); // k^3 Pk / (2pi^2)

                    vals.push_back(4.0*PI*Pk_cal*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }
                
                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p;
                                                                 return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(lkmin, lkmax,
                                                    FH_LOS_settings::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_data[ell]=muK2*ell*(ell+1)*C_TT_ell/TWOPI;
            }
            
            // copy data over
            for (int ell : all_ells)
                XY_ell_results[file_counter].push_back(XY_ell_data[ell]);
        }
    }
    
    //========================================================================//
    // interpolate the results on all ell
    //========================================================================//
    double Cell_int, dy; int npol=3;
    vector<double> dumv, dell;
    for(int ell=2; ell<=(int)all_ells.back(); ell++) dumv.push_back(ell);
    XY_ell_results[0]=dumv;
    
    for(int ell : all_ells) dell.push_back(double(ell));
    
    for(int ir=1; ir<(int)XY_ell_results.size(); ir++)
    {
        int istart=0; dumv.clear();
        
        for(int ell=2; ell<=(int)all_ells.back(); ell++)
        {
            polint_JC(&dell[0], &XY_ell_results[ir][0], XY_ell_results[ir].size(), (double)ell, istart, npol, &Cell_int, &dy);
            dumv.push_back(Cell_int);
        }
        
        XY_ell_results[ir]=dumv;
    }
        
    //========================================================================//
    // final output of all signals
    //========================================================================//
    for(int ir=0; ir<nr; ++ir)
    {
        delete j00_spline[ir]; delete j10_spline[ir];
        delete j20_spline[ir]; delete j22_spline[ir];
    }
    for(FH_LOS_mediator* mediator : LOS_mediator_objects) delete mediator;
    XY_ell_results = transpose_matrix(XY_ell_results);
    if(params->FH.power_spectrum_file)
    {
        for (const vector<double>& row : XY_ell_results)
        {
            for (const double& val : row)
                ofile << left << setw(14) << setprecision(8) << val << " ";
            ofile << endl;
        }
        ofile.close();
    }
    cout << " --> Done!" << endl << endl;
    return {std::move(table_header), std::move(XY_ell_results)};
}

//======================================================================================================
//
// Helper functions for optimized JC power spectrum setup [07/09/2026 JC+Codex].
//
//======================================================================================================
namespace
{
    struct FH_PS_Codex_sources
    {
        double j00{0.0};
        double j10{0.0};
        double j20{0.0};
        double j22{0.0};
    };

    struct FH_PS_Codex_eta_data
    {
        double k, eta0;
        bspline j00, j10, j20, j22;
    };

    double FH_PS_Codex_sum_Chebyshev_weights(int n, double theta_k)
    {
        double r=0.0;
        for(int m=(n+1)/2; m>=1; m--) r+=sin((2*m-1)*theta_k)/(2*m-1);
        return r*4.0*sin(theta_k)/(n+1);
    }

    vector<vector<double>> FH_PS_Codex_nested_Chebyshev_weights(int pmax)
    {
        //----- Avoid rebuilding the nested Chebyshev weights inside every eta integral. -----//
        int pmax_abs=abs(pmax);
        vector<vector<double>> weights(pmax_abs+1);

        for(int p=1; p<=pmax_abs; p++)
        {
            int nmax=(int)pow(2.0, p)-1;
            for(int k=1; k<nmax/2+2; k++)
            {
                double theta_k=PI*k/(nmax+1);
                weights[p].push_back(FH_PS_Codex_sum_Chebyshev_weights(nmax, theta_k));
            }
        }

        return weights;
    }

    FH_PS_Codex_sources FH_PS_Codex_eval_sources(const FH_PS_Codex_eta_data& d, double leta)
    {
        return {d.j00(leta), d.j10(leta), d.j20(leta), d.j22(leta)};
    }

    void FH_PS_Codex_add_eta_node_all_ells(const FH_PS_Codex_eta_data& d,
                                           const vector<int>& all_ells,
                                           const vector<char>& active_ells,
                                           const FH_PS_Codex_sources& S,
                                           double leta, double dx_dmu,
                                           vector<double>& node_values)
    {
        if(S.j00==0.0 && S.j10==0.0 && S.j20==0.0 && S.j22==0.0) return;

        //----- A single eta node is shared by all ell projections at this k. -----//
        double eta=exp(leta);
        double x=d.k*(d.eta0-eta);
        bool need_jell_p1=(S.j10!=0.0 || S.j20!=0.0);
        bessel_cache& bcache=bessel_cache::get_instance();

        for(size_t iell=0; iell<all_ells.size(); iell++)
        {
            if(!active_ells[iell]) continue;

            int ell=all_ells[iell];
            double dell=1.0*ell;
            //----- The 00/10/20/22 kernels only need j_ell and, sometimes, j_{ell+1}. -----//
            double jell=bcache[ell](x);
            double jell_p1=(need_jell_p1 ? bcache[ell+1](x) : 0.0);

            double j00=(S.j00!=0.0 ? jell : 0.0);
            double j10=(S.j10!=0.0 ? -jell_p1 + dell/x*jell : 0.0);
            double j20=(S.j20!=0.0 ? (3.0*dell*(dell-1.0)/2.0/x/x-1.0)*jell + 3.0/x*jell_p1 : 0.0);
            double j22=(S.j22!=0.0 ? pow(3.0/8.0*(dell+2.0)*(dell+1.0)*dell*(dell-1.0), 0.5)/x/x*jell : 0.0);

            node_values[iell]+=dx_dmu*eta*(S.j00*j00 + S.j10*j10 + S.j20*j20 + S.j22*j22);
        }
    }

    void FH_PS_Codex_integrate_eta_all_ells(const FH_PS_Codex_eta_data& d,
                                            const vector<int>& all_ells,
                                            double eta_min, double eta_max, int pmax,
                                            const vector<vector<double>>& chebyshev_weights,
                                            vector<double>& results)
    {
        int pmax_abs=abs(pmax);
        double leta_min=log(eta_min), leta_max=log(eta_max);
        double epsrel=5.0e-4, epsabs=1.0e-25;
        double dx_dmu=(leta_max-leta_min)*0.5;
        double center=(leta_max+leta_min)*0.5;
        size_t nells=all_ells.size();

        results.assign(nells, 0.0);
        if(leta_min>=leta_max) return;

        vector<char> active_ells(nells, 1);
        int nactive=(int)nells;

        //----- Keep the adaptive history per ell, but refine all active ells together. -----//
        vector<vector<double>> fvals(nells, vector<double>(1, 0.0));
        vector<double> midpoint_values(nells, 0.0);
        FH_PS_Codex_add_eta_node_all_ells(d, all_ells, active_ells,
                                          FH_PS_Codex_eval_sources(d, center),
                                          center, dx_dmu, midpoint_values);

        for(size_t iell=0; iell<nells; iell++)
        {
            fvals[iell][0]=midpoint_values[iell];
            results[iell]=2.0*midpoint_values[iell];
        }

        for(int p=2; p<=pmax_abs && nactive>0; p++)
        {
            int nmax=(int)pow(2.0, p)-1;
            int nxi=nmax/4+1;
            //----- Each refinement adds the same symmetric eta-node pairs for all active ells. -----//
            vector<vector<double>> new_pair_values(nxi, vector<double>(nells, 0.0));

            for(int ixi=0; ixi<nxi; ixi++)
            {
                int k=2*ixi+1;
                double theta=PI*k/(nmax+1);
                double mu=cos(theta);

                double leta=center+dx_dmu*mu;
                FH_PS_Codex_add_eta_node_all_ells(d, all_ells, active_ells,
                                                  FH_PS_Codex_eval_sources(d, leta),
                                                  leta, dx_dmu, new_pair_values[ixi]);

                leta=center-dx_dmu*mu;
                FH_PS_Codex_add_eta_node_all_ells(d, all_ells, active_ells,
                                                  FH_PS_Codex_eval_sources(d, leta),
                                                  leta, dx_dmu, new_pair_values[ixi]);
            }

            for(size_t iell=0; iell<nells; iell++)
            {
                if(!active_ells[iell]) continue;

                vector<double> loc_fvals(2*nxi);
                loc_fvals[0]=new_pair_values[0][iell];

                int index_f=0;
                for(int ixi=1; ixi<nxi; ixi++)
                {
                    loc_fvals[2*ixi-1]=fvals[iell][index_f++];
                    loc_fvals[2*ixi]=new_pair_values[ixi][iell];
                }
                loc_fvals[2*nxi-1]=fvals[iell][index_f];
                fvals[iell]=loc_fvals;

                double r1=DC_sumprod(fvals[iell], chebyshev_weights[p]);
                double Dr=results[iell]-r1;
                results[iell]=r1;

                if(fabs(Dr)<=max(epsabs, fabs(results[iell])*epsrel))
                {
                    active_ells[iell]=0;
                    nactive--;
                }
            }
        }
    }
}

//======================================================================================================
//
// Optimized JC power spectrum setup [07/09/2026 JC+Codex].
// Duplication keeps the original JC routine untouched above.
//
//======================================================================================================
FH_table FH_power_spectrum_macro_JC_Codex(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path;
    if(params->FH.state_file || params->FH.power_spectrum_file) path=create_path(params);
    string label=set_file_label(params);

    //========================================================================//
    cout << endl << "Initialising Bessel cache [JC Codex setup]" << endl;

    bessel_cache::get_instance().initialise();
    vector<int> all_ells = FH_bessel::ell_generator();

    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;

    int logdens=50; // set how many points per decade [50-70 is recommended]

    // k-grid
    vector<double> lk_dense = get_chebyshev_spacing(log(params->FH.kmin), log(params->FH.kmax), FH_LOS_settings::k_chebyshev_power);

    vector<double> lkvec;
    double lkmin= *min_element(lk_dense.begin(), lk_dense.end());
    double lkmax= *max_element(lk_dense.begin(), lk_dense.end());
    double decades=log10(exp(lkmax-lkmin));
    int source_spl_nk = decades*logdens;

    init_xarr(lkmin, lkmax, lkvec, source_spl_nk, 0, 0);

    // eta-grid
    double eta0    = cosm->eta(0.0)/const_Mpc;
    double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
    double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
    double letamin=log(eta_min);
    double letamax=log(eta_max);
    decades=log10(exp(letamax-letamin));
    int source_spl_neta = decades*logdens*2;

    cout << " Using nk = " << source_spl_nk << " and neta = " << source_spl_neta << endl;

    unordered_map<int, vector<double>> T_ell_k;
    unordered_map<int, vector<double>> E_ell_k;
    unordered_map<int, vector<double>> mu_ell_k;
    unordered_map<int, vector<double>> y_ell_k;
    //unordered_map<int, vector<double>> r1_ell_k;
    //unordered_map<int, vector<double>> r2_ell_k;
    unordered_map<int, vector<double>> T_corr_ell_k;

    for (int ell : all_ells)
    {
        vector<double> nulls(lk_dense.size(), 0.0);

        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        T_corr_ell_k[ell] = nulls;
        mu_ell_k[ell] = nulls;
        y_ell_k [ell] = nulls;
        //r1_ell_k[ell] = nulls;
        //r2_ell_k[ell] = nulls;
    }

    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << flush << "\033[25G";

    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    for (size_t i=0; i<lkvec.size(); i++)
    {
        cout << " " << i << flush << "\033[0E" << "\033[25G";
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, exp(lkvec[i]))} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }

    cout << "\033[K" << " --> Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // adding output of specific redshift info from one of the modes
    //========================================================================//
    vector<FH_Observer*> observers;
    if(params->FH.state_file)
        observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, params->FH.custom_outputs});

    //========================================================================//
    cout << "Running solvers" << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic, 1), \
shared(cout, params, lkvec, solvers)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%10 == 0) cout << " " << i+1 << "/" << lkvec.size() << flush << "\033[0E" << "\033[25G";

        if (exp(lkvec[i]) < 0.25) // TODO: implement better k-dependent zend setup
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.ze, params->FH.zpts);
    }

    for (auto o : observers) delete o;
    observers.clear();

    for (FH_solver* s : solvers) delete s;
    solvers.clear();

    cout << "\033[K" << " --> Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    if (LOS_mediator_objects[0]->has_variable(T) ) requests.push_back({T , T_ell_k });
    if (LOS_mediator_objects[0]->has_variable(E) ) requests.push_back({E , E_ell_k });
    if (LOS_mediator_objects[0]->has_variable(T_corr)) requests.push_back({T_corr, T_corr_ell_k});
    if (LOS_mediator_objects[0]->has_variable(mu)) requests.push_back({mu, mu_ell_k});
    if (LOS_mediator_objects[0]->has_variable(y) ) requests.push_back({y , y_ell_k });
    //if (LOS_mediator_objects[0]->has_variable(r1)) requests.push_back({r1, r1_ell_k});
    //if (LOS_mediator_objects[0]->has_variable(r2)) requests.push_back({r2, r2_ell_k});

    //========================================================================//
    // build all 2D splines for sources
    //========================================================================//
    int nr=requests.size();
    vector<bspline_2D*> j00_spline(nr), j10_spline(nr);
    vector<bspline_2D*> j20_spline(nr), j22_spline(nr);

    cout << "Building source splines" << endl;

    for(int ir=0; ir<nr; ir++)
    {
        build_2D_splines_for_request(source_spl_neta, eta_min, eta_max,
                                     LOS_mediator_objects, requests[ir].first,
                                     j00_spline[ir], j10_spline[ir],
                                     j20_spline[ir], j22_spline[ir]);
    }

    cout << "Done!" << endl << endl;

    //========================================================================//
    // for some checking
    //========================================================================//
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, T, "./IT.dat");
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, E, "./IE.dat");
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, mu, "./Imu.dat");

    //========================================================================//
    // loop over calculations
    //========================================================================//
    cout << "Performing bessel integrals "
         << "[n_k_max = " << pow(2.0, FH_LOS_settings::k_chebyshev_power) << " &"
         << " n_eta_max = " << pow(2.0, FH_LOS_settings::keta_chebyshev_power) << "]" << endl << endl;

    vector<vector<double>> eta_chebyshev_weights=FH_PS_Codex_nested_Chebyshev_weights(FH_LOS_settings::keta_chebyshev_power);

    for(int ir=0; ir<nr; ir++)
    {
        cout << "Starting request: " << PS_request_to_string(requests[ir].first) << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, requests, ir, lk_dense, all_ells, eta_min, eta_max, eta0, j00_spline, j10_spline, j20_spline, j22_spline, eta_chebyshev_weights)
#endif
        for (size_t kk=0; kk<lk_dense.size(); ++kk)
        {
            if ((kk+1)%1024 == 0) cout << " " << kk+1 << "/" << lk_dense.size()+1 << flush << "\033[0E" << "\033[25G";

            FH_PS_Codex_eta_data Id;
            Id.k=exp(lk_dense[kk]);
            Id.eta0=eta0;
            Id.j00 = j00_spline[ir]->get_spline_at_x(lk_dense[kk]);
            Id.j10 = j10_spline[ir]->get_spline_at_x(lk_dense[kk]);
            Id.j20 = j20_spline[ir]->get_spline_at_x(lk_dense[kk]);
            Id.j22 = j22_spline[ir]->get_spline_at_x(lk_dense[kk]);

            // At fixed k, all ell eta-integrals reuse these four source splines.
            vector<double> ell_results;
            FH_PS_Codex_integrate_eta_all_ells(Id, all_ells, eta_min, eta_max,
                                               FH_LOS_settings::keta_chebyshev_power,
                                               eta_chebyshev_weights, ell_results);

            for(size_t iell=0; iell<all_ells.size(); iell++)
                requests[ir].second[all_ells[iell]][kk]=ell_results[iell];
        }

        cout << "\033[K" << " --> Done with request " << PS_request_to_string(requests[ir].first) << endl << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects)
        delete o;
    LOS_mediator_objects.clear();

    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << flush;

    string fname{ path + "power_spectra" + label + params->addname};
    ofstream ofile;
    if(params->FH.power_spectrum_file)
    {
        ofile.open(fname.c_str());
        if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
        ofile << left << setw(14) << setprecision(8) << "#ell" << " ";
    }
    vector<string> table_header={"ell"};

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);
    vector<double> XY_ell_data(*std::max_element(all_ells.begin(), all_ells.end())+1);

    for (size_t i=0; i<requests.size(); ++i)
    {
        for (size_t j=i; j<requests.size(); ++j)
        {
            string col = PS_request_to_string(requests[i].first) + "_" + PS_request_to_string(requests[j].first);
            table_header.push_back(col);
            if(params->FH.power_spectrum_file) ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    }
    if(params->FH.power_spectrum_file) ofile << endl;

    for (int ell : all_ells)
        XY_ell_results[0].push_back(ell);

    //========================================================================//
    // the actual integral
    //========================================================================//
    PS_data PSd{params->FH.A0, params->FH.nS, params->FH.nrun, params->FH.k0, 0, 0};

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
                    double Pk_cal = evaluate_Pk_cal(exp(lk_dense[kk]), PSd); // k^3 Pk / (2pi^2)

                    vals.push_back(4.0*PI*Pk_cal*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }

                pair<int, vector<double>> integrand_data{ -1, vals };

                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p;
                                                                 return d->second[++d->first]; };

                double C_TT_ell = chebyshev_in_regs(lkmin, lkmax,
                                                    FH_LOS_settings::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_data[ell]=muK2*ell*(ell+1)*C_TT_ell/TWOPI;
            }

            // copy data over
            for (int ell : all_ells)
                XY_ell_results[file_counter].push_back(XY_ell_data[ell]);
        }
    }

    //========================================================================//
    // interpolate the results on all ell
    //========================================================================//
    double Cell_int, dy; int npol=3;
    vector<double> dumv, dell;
    for(int ell=2; ell<=(int)all_ells.back(); ell++) dumv.push_back(ell);
    XY_ell_results[0]=dumv;

    for(int ell : all_ells) dell.push_back(double(ell));

    for(int ir=1; ir<(int)XY_ell_results.size(); ir++)
    {
        int istart=0; dumv.clear();

        for(int ell=2; ell<=(int)all_ells.back(); ell++)
        {
            polint_JC(&dell[0], &XY_ell_results[ir][0], XY_ell_results[ir].size(), (double)ell, istart, npol, &Cell_int, &dy);
            dumv.push_back(Cell_int);
        }

        XY_ell_results[ir]=dumv;
    }

    //========================================================================//
    // final output of all signals
    //========================================================================//
    for(int ir=0; ir<nr; ++ir)
    {
        delete j00_spline[ir]; delete j10_spline[ir];
        delete j20_spline[ir]; delete j22_spline[ir];
    }
    for(FH_LOS_mediator* mediator : LOS_mediator_objects) delete mediator;
    XY_ell_results = transpose_matrix(XY_ell_results);
    if(params->FH.power_spectrum_file)
    {
        for (const vector<double>& row : XY_ell_results)
        {
            for (const double& val : row)
                ofile << left << setw(14) << setprecision(8) << val << " ";
            ofile << endl;
        }
        ofile.close();
    }
    cout << " --> Done!" << endl << endl;
    return {std::move(table_header), std::move(XY_ell_results)};
}

//======================================================================================================
//
// tensor mode power spectrum setup routine with improvements
//
//======================================================================================================
void FH_power_spectrum_macro_tensor(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=create_path(params);
    string label=set_file_label(params);

    //========================================================================//
    cout << endl << "Initialising Bessel cache [tensor setup]" << endl;
    
    bessel_cache::get_instance().initialise();
    vector<int> all_ells = FH_bessel::ell_generator();

    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Creating all the containers" << endl;
    
    int logdens=50; // set how many points per decade [50-70 is recommended]

    // k-grid
    vector<double> lk_dense = get_chebyshev_spacing(log(params->FH.kmin), log(params->FH.kmax), FH_LOS_settings::k_chebyshev_power);

    vector<double> lkvec;
    double lkmin= *min_element(lk_dense.begin(), lk_dense.end());
    double lkmax= *max_element(lk_dense.begin(), lk_dense.end());
    double decades=log10(exp(lkmax-lkmin));
    int source_spl_nk = decades*logdens;
    
    init_xarr(lkmin, lkmax, lkvec, source_spl_nk, 0, 0);

    // eta-grid
    double eta0    = cosm->eta(0.0)/const_Mpc;
    double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
    double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
    double letamin=log(eta_min);
    double letamax=log(eta_max);
    decades=log10(exp(letamax-letamin));
    int source_spl_neta = decades*logdens*2;

    cout << " Using nk = " << source_spl_nk << " and neta = " << source_spl_neta << endl;
    
    unordered_map<int, vector<double>> T_ell_k, E_ell_k, B_ell_k;
    
    for (int ell : all_ells)
    {
        vector<double> nulls(lk_dense.size(), 0.0);
        
        T_ell_k [ell] = nulls;
        E_ell_k [ell] = nulls;
        B_ell_k[ell] = nulls;
    }
    
    cout << "Done!" << endl << endl;;
    //========================================================================//

    //========================================================================//
    cout << "Creating solvers" << flush << "\033[25G";
    
    vector<FH_solver*> solvers;
    vector<FH_LOS_mediator*> LOS_mediator_objects;
    for (size_t i=0; i<lkvec.size(); i++)
    {
        cout << " " << i << flush << "\033[0E" << "\033[25G";
        solvers.push_back( new FH_solver{create_ode_def(params, cosm, exp(lkvec[i]))} );
        LOS_mediator_objects.push_back( new FH_LOS_mediator(solvers[i]) );
    }
    
    cout << "\033[K" << " --> Done!" << endl << endl;
    //========================================================================//
    
    //========================================================================//
    // adding output of specific redshift info from one of the modes
    //========================================================================//
    vector<FH_Observer*> observers;
    observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, params->FH.custom_outputs});

    //========================================================================//
    cout << "Running solvers" << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic, 1), \
shared(cout, params, lkvec, solvers)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%10 == 0) cout << " " << i+1 << "/" << lkvec.size() << flush << "\033[0E" << "\033[25G";

        if (exp(lkvec[i]) < 0.25) // TODO: implement better k-dependent zend setup
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.ze, params->FH.zpts);
    }

    for (auto o : observers) delete o;
    observers.clear();
    
    for (FH_solver* s : solvers) delete s;
    solvers.clear();
    
    cout << "\033[K" << " --> Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // Loop over variables
    //========================================================================//
    using req_dat = pair<PS_request, unordered_map<int, vector<double>>&>;
    vector<req_dat> requests;
    if (LOS_mediator_objects[0]->has_variable(T) ) requests.push_back({T, T_ell_k });
    if (LOS_mediator_objects[0]->has_variable(E) ) requests.push_back({E, E_ell_k });
    if (LOS_mediator_objects[0]->has_variable(B) ) requests.push_back({B, B_ell_k });

    //========================================================================//
    // build all 2D splines for sources [only j22 part will be needed...]
    //========================================================================//
    int nr=requests.size();
    vector<bspline_2D*> j22_spline(nr), e2_spline(nr), b2_spline(nr);

    cout << "Building source splines" << endl;
    
    for(int ir=0; ir<nr; ir++)
    {
        build_2D_splines_for_request_tensor(source_spl_neta, eta_min, eta_max,
                                            LOS_mediator_objects, requests[ir].first,
                                            j22_spline[ir], e2_spline[ir], b2_spline[ir]);
    }
    
    cout << "Done!" << endl << endl;

    //========================================================================//
    // loop over calculations
    //========================================================================//
    cout << "Performing bessel integrals "
         << "[n_k_max = " << pow(2.0, FH_LOS_settings::k_chebyshev_power) << " &"
         << " n_eta_max = " << pow(2.0, FH_LOS_settings::keta_chebyshev_power) << "]" << endl << endl;

    for(int ir=0; ir<nr; ir++)
    {
        cout << "Starting request: " << PS_request_to_string(requests[ir].first) << flush << "\033[25G";

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic,1), \
shared(cout, requests, ir, lk_dense, all_ells, eta_min, eta_max, eta0, j22_spline, e2_spline, b2_spline)
#endif
        for (size_t kk=0; kk<lk_dense.size(); ++kk)
        {
            if ((kk+1)%1024 == 0) cout << " " << kk+1 << "/" << lk_dense.size()+1 << flush << "\033[0E" << "\033[25G";

            Int_d2Idkdeta_bspl_data Id;
            Id.k=exp(lk_dense[kk]);
            Id.eta0=eta0;
            Id.do_tensor=1;
            Id.req=requests[ir].first;
            Id.j22 = j22_spline[ir]->get_spline_at_x(log(Id.k));
            Id.e2  = e2_spline [ir]->get_spline_at_x(log(Id.k));
            Id.b2  = b2_spline [ir]->get_spline_at_x(log(Id.k));

            for (int ell : all_ells)
            {
                Id.ell=ell;
                requests[ir].second[ell][kk]=Integrate_eta(Id, eta_min, eta_max, FH_LOS_settings::keta_chebyshev_power);
            }
        }
        
        cout << "\033[K" << " --> Done with request " << PS_request_to_string(requests[ir].first) << endl << endl;
    }

    for (FH_LOS_mediator* o : LOS_mediator_objects)
        delete o;
    LOS_mediator_objects.clear();
    
    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    cout << "Performing k integral" << flush;

    string fname{ path + "power_spectra_tensor" + label + params->addname};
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

    //========================================================================//
    // the actual integral
    //========================================================================//
    PS_data PSd{params->FH.A0, params->FH.nS, params->FH.nrun, params->FH.k0, params->FH.r, params->FH.nT};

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
                    double Pk_cal = evaluate_Pk_cal_T(exp(lk_dense[kk]), PSd); // k^3 Pk / (2pi^2)

                    vals.push_back(4.0*PI*Pk_cal*requests[i].second[ell][kk]*requests[j].second[ell][kk]);
                }
                
                pair<int, vector<double>> integrand_data{ -1, vals };
                
                auto integrand = [](double lk, void* p)->double{ pair<int, vector<double>> *d = (pair<int, vector<double>> *)p;
                                                                 return d->second[++d->first]; };
                
                double C_TT_ell = chebyshev_in_regs(lkmin, lkmax,
                                                    FH_LOS_settings::k_chebyshev_power,
                                                    integrand, &integrand_data, 1, 0);

                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_data[ell]=muK2*ell*(ell+1)*C_TT_ell/TWOPI;
            }
            
            // copy data over
            for (int ell : all_ells)
                XY_ell_results[file_counter].push_back(XY_ell_data[ell]);
        }
    }
    
    //========================================================================//
    // interpolate the results on all ell
    //========================================================================//
    double Cell_int, dy; int npol=3;
    vector<double> dumv, dell;
    for(int ell=2; ell<=(int)all_ells.back(); ell++) dumv.push_back(ell);
    XY_ell_results[0]=dumv;
    
    for(int i=0; i<(int)all_ells.back(); i++) dell.push_back((double)all_ells[i]);
    
    for(int ir=1; ir<(int)XY_ell_results.size(); ir++)
    {
        int istart=0; dumv.clear();
        
        for(int ell=2; ell<=(int)all_ells.back(); ell++)
        {
            polint_JC(&dell[0], &XY_ell_results[ir][0], XY_ell_results[ir].size(), (double)ell, istart, npol, &Cell_int, &dy);
            dumv.push_back(Cell_int);
        }
        
        XY_ell_results[ir]=dumv;
    }
        
    //========================================================================//
    // final output of all signals
    //========================================================================//
    XY_ell_results = transpose_matrix(XY_ell_results);
    for (const vector<double>& row : XY_ell_results)
    {
        for (const double& val : row)
            ofile << left << setw(14) << setprecision(8) << val << " ";
        ofile << endl;
    }

    ofile.close();
    
    cout << " --> Done!" << endl << endl;
}

//======================================================================================================
// setup for 2D integrations
//======================================================================================================
struct Int_2D_d2Idkdeta_data
{
    int ell;
    double eta0;
    PS_data PSd;
    int pmax_e; double letamin, letamax;
    vector<bspline_2D*> j00_spline, j10_spline, j20_spline, j22_spline;
    int ir, jr;
    double k;
    bspline j00_spline_r, j10_spline_r, j20_spline_r, j22_spline_r;
};

double Int_2D_d2Idkdeta_eta(double leta, void *p)
{
    Int_2D_d2Idkdeta_data &d=*(Int_2D_d2Idkdeta_data *)p;
    
    double eta=exp(leta);
    
    double j00=FH_bessel::j_ell_00(d.ell, d.k*(d.eta0-eta));
    double j10=FH_bessel::j_ell_10(d.ell, d.k*(d.eta0-eta));
    double j20=FH_bessel::j_ell_20(d.ell, d.k*(d.eta0-eta));
    double j22=FH_bessel::j_ell_22(d.ell, d.k*(d.eta0-eta));
    
    double Sr=d.j00_spline_r(leta)*j00+d.j10_spline_r(leta)*j10
             +d.j20_spline_r(leta)*j20+d.j22_spline_r(leta)*j22;

    return eta*Sr;
}

double Int_2D_d2Idkdeta_k(double lk, void *p)
{
    Int_2D_d2Idkdeta_data &d=*(Int_2D_d2Idkdeta_data *)p;
    
    double k=exp(lk), Pk_cal=evaluate_Pk_cal(k, d.PSd);

    d.k=k;
    d.j00_spline_r = d.j00_spline[d.ir]->get_spline_at_x(lk);
    d.j10_spline_r = d.j10_spline[d.ir]->get_spline_at_x(lk);
    d.j20_spline_r = d.j20_spline[d.ir]->get_spline_at_x(lk);
    d.j22_spline_r = d.j22_spline[d.ir]->get_spline_at_x(lk);

    int neval=0;
    double epsrel=1.0e-4, epsabs=1.0e-20;
    double Si=0.0, Sj=0.0;
    Integrate_using_Chebyshev(d.letamin, d.letamax, d.pmax_e, -epsrel, epsabs, Int_2D_d2Idkdeta_eta, &d, &neval, &Si);

    if(d.ir!=d.jr)
    {
        d.j00_spline_r = d.j00_spline[d.jr]->get_spline_at_x(lk);
        d.j10_spline_r = d.j10_spline[d.jr]->get_spline_at_x(lk);
        d.j20_spline_r = d.j20_spline[d.jr]->get_spline_at_x(lk);
        d.j22_spline_r = d.j22_spline[d.jr]->get_spline_at_x(lk);
        
        Integrate_using_Chebyshev(d.letamin, d.letamax, d.pmax_e, -epsrel, epsabs, Int_2D_d2Idkdeta_eta, &d, &neval, &Sj);
    }
    else Sj=Si;
    
    return 4.0*PI*Pk_cal*Si*Sj;
}

//======================================================================================================
double Integrate_2D_k_eta(int ell, double eta0, PS_data &PSd,
                          int pmax_k, double lkmin, double lkmax,
                          int pmax_e, double letamin, double letamax,
                          vector<bspline_2D*> &j00_spline,
                          vector<bspline_2D*> &j10_spline,
                          vector<bspline_2D*> &j20_spline,
                          vector<bspline_2D*> &j22_spline,
                          int ir, int jr)
{
    // here all eta and k are in units of Mpc and Mpc^-1
    Int_2D_d2Idkdeta_data d;
    d.ell=ell;
    d.eta0=eta0;
    d.PSd=PSd;
    d.pmax_e=pmax_e;
    d.letamin=letamin; d.letamax=letamax;
    d.j00_spline=j00_spline; d.j10_spline=j10_spline;
    d.j20_spline=j20_spline; d.j22_spline=j22_spline;
    d.ir=ir; d.jr=jr;

    int neval=0;
    double epsrel=5.0e-4, epsabs=1.0e-20;
    double r=0.0;
    Integrate_using_Chebyshev(lkmin, lkmax, pmax_k, -epsrel, epsabs, Int_2D_d2Idkdeta_k, &d, &neval, &r);
    
    return r;
}

//======================================================================================================
//
// Power spectrum setup routines with interpolation and adaptive integration
//
//======================================================================================================
void FH_power_spectrum_macro_adaptive(Parameters_from_initfile* params, Cosmos* cosm)
{
    string path=create_path(params);
    string label=set_file_label(params);

    //========================================================================//
    cout << endl << "Initialising Bessel cache [adaptive integration setup]" << endl;
    
    bessel_cache::get_instance().initialise();
    vector<int> all_ells = FH_bessel::ell_generator();
    
    cout << "Done!" << endl << endl;
    //========================================================================//
    
    //========================================================================//
    cout << "Creating k-grid and integration tables" << endl;
    
    int logdens=50; // set how many points per decade [50-70 is recommended]
    
    // Chebyshev tables for integration in k and eta
    setup_nested_Chebyshev_table(max(FH_LOS_settings::k_chebyshev_power, FH_LOS_settings::keta_chebyshev_power));

    // k-grid
    vector<double> lkvec;
    double lkmin=log(params->FH.kmin), lkmax=log(params->FH.kmax);
    double decades=log10(exp(lkmax-lkmin));
    int source_spl_nk = decades*logdens;
    
    init_xarr(lkmin, lkmax, lkvec, source_spl_nk, 0, 0);

    // eta-grid
    double eta0    = cosm->eta(0.0)/const_Mpc;
    double eta_min = cosm->eta(FH_LOS_settings::zmax)/const_Mpc;
    double eta_max = cosm->eta(FH_LOS_settings::zmin)/const_Mpc;
    double letamin=log(eta_min);
    double letamax=log(eta_max);
    decades=log10(exp(letamax-letamin));
    int source_spl_neta = decades*logdens*2;

    cout << " Using nk = " << source_spl_nk << " and neta = " << source_spl_neta << endl;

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
    // adding output of specific redshift info from one of the modes
    //========================================================================//
    vector<FH_Observer*> observers;
    observers.push_back(new FH_custom_state_observer{solvers[0], path, label, params->addname, params->FH.custom_outputs});
    
    //========================================================================//
    cout << "Running solvers" << endl;

#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic, 1), \
shared(cout, params, lkvec, solvers)
#endif
    for (size_t i=0; i<lkvec.size(); i++)
    {
        if ((i+1)%100 == 0) cout << i+1 << "/" << lkvec.size() << endl;
        
        if (exp(lkvec[i]) < 0.25) // TODO: implement better k-dependent zend setup
            solvers[i]->solve_system(params->FH.zs, params->FH.ze, params->FH.zpts);
        else
            solvers[i]->solve_system(params->FH.zs, 500.0, params->FH.ze, params->FH.zpts);
    }
    
    for (auto o : observers) delete o;
    observers.clear();
    
    for (FH_solver* s : solvers) delete s;
    solvers.clear();

    cout << "Done!" << endl << endl;
    //========================================================================//

    //========================================================================//
    // pick variables
    //========================================================================//
    vector<PS_request> requests;
    
    if (LOS_mediator_objects[0]->has_variable(T) ) requests.push_back(T);
    if (LOS_mediator_objects[0]->has_variable(E) ) requests.push_back(E);
    if (LOS_mediator_objects[0]->has_variable(mu)) requests.push_back(mu);
    if (LOS_mediator_objects[0]->has_variable(y) ) requests.push_back(y);
    if (LOS_mediator_objects[0]->has_variable(r1)) requests.push_back(r1);
    if (LOS_mediator_objects[0]->has_variable(r2)) requests.push_back(r2);

    //========================================================================//
    // build all 2D splines for sources
    //========================================================================//
    int nr=requests.size();
    vector<bspline_2D*> j00_spline(nr), j10_spline(nr);
    vector<bspline_2D*> j20_spline(nr), j22_spline(nr);

    cout << "Building source splines" << endl;

    for(int ir=0; ir<nr; ir++)
    {
        build_2D_splines_for_request(source_spl_neta, eta_min, eta_max,
                                     LOS_mediator_objects, requests[ir],
                                     j00_spline[ir], j10_spline[ir],
                                     j20_spline[ir], j22_spline[ir]);
    }
    
    cout << "Done!" << endl << endl;

    //========================================================================//
    // output source for fixed eta
    //========================================================================//
    //double eta = cosm->eta(1100.0)/const_Mpc;
    //
    //output_Sources(eta0, eta, all_ells, LOS_mediator_objects, T, "./ST.dat");
    //output_Sources(eta0, eta, all_ells, LOS_mediator_objects, E, "./SE.dat");
    //
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, T, "./IT.dat");
    //output_Integral_eta(eta0, eta_min, eta_max, all_ells, LOS_mediator_objects, E, "./IE.dat");

    //========================================================================//
    // computing power spectra
    //========================================================================//
    cout << "Performing Cell integrals " << endl;

    string fname{ path + "power_spectra" + label + params->addname};
    ofstream ofile{ fname.c_str() };
    if(!ofile) throw_error("FH_power_spectrum_macro", "Unable to open output file " + fname, 1);
    ofile.precision(16);
    ofile  << left << setw(14) << setprecision(8) << "# ell" << " ";

    vector<vector<double>> XY_ell_results( (int)requests.size()*((int)requests.size()+1)/2 + 1);
    vector<double> XY_ell_data(*std::max_element(all_ells.begin(), all_ells.end())+1);
    
    for(int ir=0; ir<nr; ir++)
        for(int jr=0; jr<nr; jr++)
        {
            string col = PS_request_to_string(requests[ir]) + "_" + PS_request_to_string(requests[jr]);
            ofile << left << setw(14) << setprecision(8) << col << " ";
        }
    ofile << endl;

    for (int ell : all_ells) XY_ell_results[0].push_back(ell);

    //========================================================================//
    // the actual integral
    //========================================================================//
    int file_counter = 0;
    
    PS_data PSd{params->FH.A0, params->FH.nS, params->FH.nrun, params->FH.k0};
    
    for(int ir=0; ir<nr; ir++)
    {
        for(int jr=0; jr<nr; jr++)
        {
            file_counter++;
            
            cout << "Starting computation for " << PS_request_to_string(requests[ir]) << PS_request_to_string(requests[jr]) << endl;
            
#ifdef OPENMP_ACTIVATED
#pragma omp parallel for ordered default(none), schedule(dynamic, 1), \
shared(cout, all_ells, PSd, lkvec, cosm, solvers, eta0, letamin, letamax, \
j00_spline, j10_spline, j20_spline, j22_spline, ir, jr, XY_ell_data)
#endif
            for (int ell : all_ells)
            {
                cout << ell << endl;
                
                // integral over eta at fixed k internally
                // integral over k is the outer integral
                double C_TT_ell=Integrate_2D_k_eta(ell, eta0, PSd,
                                                   FH_LOS_settings::k_chebyshev_power, lkvec[0], lkvec.back(),
                                                   FH_LOS_settings::keta_chebyshev_power, letamin, letamax,
                                                   j00_spline, j10_spline, j20_spline, j22_spline, ir, jr);
                
                double muK2=pow(cosm->TCMB(0)*1.0e+6, 2);
                XY_ell_data[ell]=muK2*ell*(ell+1)*C_TT_ell/TWOPI;
            }
            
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
    
    return;
}
