//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include "freq_hierarchy.hpp"
#include "Source_functions.hpp"
#include "Initial_conditions.h"
#include "ODE_defs.hpp"
#include "ODE_defs_aniso.hpp"
#include "ODE_defs_yn_aniso.hpp"
#include "Cosmos.h"

//============================================================================//
//
// yn aniso setup
//
//============================================================================//
yn_aniso_system::yn_aniso_system(Cosmos* cosm_ptr, double k_in, yn_aniso_system_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;
    pars.include_pol=1;         // currently always assumes polarization is added
    heater = new No_heating{};
    source = new No_Source{};

    // expert setting: this controls factor of 4 in Q_dot correction to theta^(1)_e
    // version from earlier setup missed factor of 4
    // correct version with factor of 4! <--> use_fac4_Q0==true
    use_fac4_Q0=true;

    // add distortion corrections to temperature equation [TODO: needs fixing]
    pars.corr_Theta=0;

    k_Mpc=k_in;
    kv=k_in/const_Mpc;
    n_neutrino=max(pars.ell_max_nu, 4)+1;
    n_theta   =max(pars.ell_max_T , 4)+1;
    n_FH      =max(pars.ell_max_FH, 4)+1;

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    xc_functions.init(*cosm_ptr, pars.xc_treatment);

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
    set_solver_acc(); // improved settings for solver precision

    //========================================================================//
    // load precomputed mixing matrices
    //========================================================================//
    Kompaneets_matrix = FH_read_MK_matrix(pars.n_max);
    Thermalization_matrix=Kompaneets_matrix;
    //FH_show_matrix(Kompaneets_matrix);

    Boost_matrix = FH_read_MB_matrix(pars.n_max);
    if(!pars.corr_Theta) Boost_matrix[0][0] = 0.0;
    //FH_show_matrix(Boost_matrix);
    
    // MD=MB(MB-3)
    DopplerS_matrix=FH_read_MD_matrix(pars.n_max);
    
    // add the -S term [comment this still means one has to add 4theta_e from heating
    for (size_t i=0; i<DopplerS_matrix[0].size()-1; ++i)
    {
        DopplerS_matrix[1][i] -=  FH_epsilon_S[i] +4.0*FH_eta_S[i];
        if(pars.n_max>0) DopplerS_matrix[2][i] -= -4.0*FH_eta_S[i];
    }
    DopplerS_matrix[1].back() -= FH_epsilon_S.back() + 4.0*FH_eta_S.back();
    if(pars.n_max>0) DopplerS_matrix[2].back() -= -4.0*FH_eta_S.back();

    //FH_show_matrix(DopplerS_matrix); wait_f_r();

    //========================================================================//
    // other memory
    //========================================================================//
    y00.resize(pars.n_max+3, 0.0);
    y10.resize(pars.n_max+3, 0.0);
    
    // scattering and boosting terms
    MT_y00.resize(pars.n_max+3, 0.0);
    MT_y10.resize(pars.n_max+3, 0.0);
    MB_y00.resize(pars.n_max+3, 0.0);
    MK_y00.resize(pars.n_max+3, 0.0);

    // perturbed photon source
    D0.resize(pars.n_max+3, 0.0);
    dD0=D0;
    
    // perturbed scattering source
    MDS_y00.resize(pars.n_max+3, 0.0);

    // driving terms
    b_vec_p.resize(pars.n_max+3, 0.0); b_vec_v.resize(pars.n_max+3, 0.0);
    db_vec_p=b_vec_p; db_vec_v=b_vec_v;

    // heating terms
    Q0_vec.resize(pars.n_max+3, 0.0);
    Q1_vec.resize(pars.n_max+3, 0.0);
    dQ1_vec.resize(pars.n_max+3, 0.0);
    dS_dz.resize(pars.n_max+3, 0.0);
    dS1_dz.resize(pars.n_max+3, 0.0);

    //========================================================================//
    // for sources
    //========================================================================//
    j00_source_y.resize(pars.n_max+3, 0.0);
    j10_source_y.resize(pars.n_max+3, 0.0);
    j20_source_y.resize(pars.n_max+3, 0.0);
}

//============================================================================//
void yn_aniso_system::clear_all_vectors()
{
    y00.clear(); y10.clear();
    
    MT_y00.clear(); MT_y10.clear();
    MB_y00.clear();
    D0.clear(); dD0.clear();
    MK_y00.clear();
    MDS_y00.clear();
    
    b_vec_p.clear(); b_vec_v.clear();
    db_vec_p.clear(); db_vec_v.clear();

    Q0_vec.clear();
    Q1_vec.clear(); dQ1_vec.clear();
    
    dS_dz.clear(); dS1_dz.clear();

    j00_source_y.clear(); j10_source_y.clear(); j20_source_y.clear();
    j00_source_r.clear(); j10_source_r.clear(); j20_source_r.clear();

    Kompaneets_matrix.clear(); Boost_matrix.clear(); DopplerS_matrix.clear();
    Thermalization_matrix.clear();
}

//============================================================================//
int yn_aniso_system::set_indices()
{
    int counter = 0;

    //========================================================================//
    // background distortion part ordered as [theta, y0, y1, ... ymax, mu]
    // Comment: reorder background sequence to be able to simply loop
    //========================================================================//
    index_map["theta_bg"] = counter++;
    for (int n{0}; n<=pars.n_max; ++n)
        index_map["y_" + to_string(n) + "_bg"] = counter++;
    index_map["mu_bg"] = counter++;

    //========================================================================//
    // perturbed variables
    //========================================================================//
    index_map["phi"] = counter++;
    index_map["delta_dm"] = counter++;
    index_map["v_dm"] = counter++;
    index_map["delta_b"] = counter++;
    index_map["v_b"] = counter++;
    
    for (int i{0}; i<n_neutrino; ++i)
        index_map["nu_" + to_string(i)] = counter++;

    for (int n{0}; n<=pars.n_max; ++n)
        for (int ell{0}; ell<n_FH; ++ell)
            index_map["y_" + to_string(n) + "_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_FH; ++ell)
        index_map["mu_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_theta; ++ell)
        index_map["theta_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_theta; ++ell)
        index_map["thetaP_" + to_string(ell)] = counter++;

    //========================================================================//
    // save indices
    //========================================================================//
    index_theta_bg = index_map["theta_bg"];
    index_y_bg = index_map["y_0_bg"];
    index_mu_bg = index_map["mu_bg"];

    index_phi = index_map["phi"];
    index_delta_dm = index_map["delta_dm"];
    index_v_dm = index_map["v_dm"];
    index_delta_b = index_map["delta_b"];
    index_v_b = index_map["v_b"];
    index_neutrino = index_map["nu_0"];
    index_y = index_map["y_0_0"];
    index_mu = index_map["mu_0"];
    index_theta = index_map["theta_0"];
    index_theta_P = index_map["thetaP_0"];

    return counter;
}

//============================================================================//
void yn_aniso_system::set_solver_acc()
{
    for(int i=0; i<number_eqs; i++)
    {
        FH_ODE_def::set_abs_tol(i, 1.0e-5);
        FH_ODE_def::set_rel_tol(i, 1.0e-4);
    }
    
    // main distortion parts with absolute precision
    FH_ODE_def::set_abs_tol(index_theta_bg, 1.0e-12);
    FH_ODE_def::set_abs_tol(index_y_bg    , 1.0e-12);
    FH_ODE_def::set_abs_tol(index_mu_bg   , 1.0e-12);

    // potential, delta and v parts
    FH_ODE_def::set_abs_tol(index_phi,      1.0e-5);
    FH_ODE_def::set_abs_tol(index_delta_dm, 1.0e-5);
    FH_ODE_def::set_abs_tol(index_v_dm,     1.0e-5);
    FH_ODE_def::set_abs_tol(index_delta_b,  1.0e-5);
    FH_ODE_def::set_abs_tol(index_v_b,      1.0e-5);

    // main photon parts
    for(int ell=0; ell<=min(4, n_theta); ell++)
    {
        FH_ODE_def::set_abs_tol(index_theta  +ell, 1.0e-5);
        FH_ODE_def::set_abs_tol(index_theta_P+ell, 1.0e-5);
    }

    // main neutrino parts
    for(int ell=0; ell<=min(4, n_neutrino); ell++)
    {
        FH_ODE_def::set_abs_tol(index_neutrino  +ell, 1.0e-5);
    }

    // main distortion parts
    for(int ell=0; ell<=min(4, n_FH); ell++)
    {
        FH_ODE_def::set_abs_tol(index_y +ell, 1.0e-12);
        FH_ODE_def::set_abs_tol(index_mu+ell, 1.0e-12);
    }
}

//============================================================================//
// COMMENT: this is an experimental routine since it is not expected that the
//          system properly conserves equilibrium
//============================================================================//
void yn_aniso_system::set_initial_spectrum(double z)
{
    if(!pars.initial_distortion) return;

    background_update(z);

    vector<double> yin=heater->y_initial(bg, pars.n_max);
    vector<double> MByin=M_dot_V(Boost_matrix, yin);

    for(int iy=0; iy<pars.n_max+3; iy++)
    {
        _state.y[index_theta_bg+iy]+=yin[iy];

        int SD_index = (iy==0 ? index_theta : index_y + (iy-1)*n_FH);
        for(int ell=0; ell<n_theta; ell++)
            _state.y[SD_index+ell]+=_state.y[index_theta+ell]*MByin[iy];
    }

    yin=source->y_initial(bg, pars.n_max);
    MByin=M_dot_V(Boost_matrix, yin);

    for(int iy=0; iy<pars.n_max+3; iy++)
    {
        _state.y[index_theta_bg+iy]+=yin[iy];

        int SD_index = (iy==0 ? index_theta : index_y + (iy-1)*n_FH);
        for(int ell=0; ell<n_theta; ell++)
            _state.y[SD_index+ell]+=_state.y[index_theta+ell]*MByin[iy];
    }

    return;
}

//============================================================================//
double yn_aniso_system::check_Dz(double z)      // check what Dz ODE_def signals
{
    background_update(z);

    return min(heater->suggested_Dzabs(bg), source->suggested_Dzabs(bg));
}

//============================================================================//
void yn_aniso_system::set_adiabatic(double z)
{
    double ktau = k_Mpc*splines->eta(z);
    
    set_initial_conditions_all(ktau, z, cosm, index_phi,
                               index_delta_dm, index_v_dm,
                               index_delta_b, index_v_b,
                               index_theta, index_neutrino,
                               &_state.y[0], number_eqs, "adiabatic");
    
    set_initial_spectrum(z);

    // for checking stop criterion
    y_initial=_state.y;
}

//============================================================================//
void yn_aniso_system::background_update(double z)
{
    if(bg.zv == z) return;

    // Background
    bg.zv = z;
    bg.Hz = cosm->H(z);
    bg.a = 1.0/(1.0+z);
    bg.tcos = splines->tcos(z);
    bg.Hc = bg.a*bg.Hz/const_cl;
    bg.kappa = FOURPI*const_G*pow(bg.a/const_cl, 2.0);
    bg.R = cosm->R_bg(z);
    bg.sig_s2 = pow(cosm->c_sb(z), 2.0);
    bg.eta = splines->eta(z)*const_Mpc;
    bg.g_visi = splines->g_visi(z);

    bg.deta_dz = cosm->deta_dz(z);

    bg.dtau_deta = cosm->dtau_deta(z);
    bg.theta_cmb = cosm->ThetaCMB(z);
    bg.dysc_deta = bg.dtau_deta*bg.theta_cmb;

    bg.rho_dm = cosm->rho_dm(z);
    bg.rho_b  = cosm->rho_baryon(z);
    bg.rho_g  = cosm->rho_gamma(z);
    bg.rho_Nu = cosm->rho_Nu(z);

    bg.TCMB = cosm->TCMB(z);
    bg.NH   = cosm->NH(z);
    bg.xc   = xc_functions.get_x_crit(z);
    bg.aT   = bg.xc*FH_constants::gamma_T;
    bg.amu  = bg.xc*FH_constants::gamma_N;
    
    //----------------------------------------------------------------------
    // only update modified terms
    //----------------------------------------------------------------------
    Thermalization_matrix    [0].back()=Kompaneets_matrix    [0].back()+bg.aT ;
    Thermalization_matrix.back().back()=Kompaneets_matrix.back().back()-bg.amu;
    //FH_show_matrix(Thermalization_matrix); wait_f_r();
    
    //----------------------------------------------------------------------
    // update sources
    //----------------------------------------------------------------------
    // update heating term
    dQ_dz=heater->eval(bg);
    
    // update photon source term
    dS_dz=source->eval(bg);
}

//============================================================================//
void yn_aniso_system::algebraic_update(double z, double* state, int col)
{
    algebraic_update_FH(z, kv, bg, pv,
                        index_phi, index_delta_dm, index_delta_b,
                        index_v_b, index_theta, index_neutrino, state, col);
}

//============================================================================//
// get background y^(0)-vector (including all variables)
//============================================================================//
void yn_aniso_system::Get_y0_0(double* state, vector<double> &y)
{
    // made routine independ of ordering
    y[0] = state[index_theta_bg];
    
    // get all yn monopole terms
    for (int n{0}; n<=pars.n_max; ++n)
        y[n+1] = state[index_y_bg + n];
    
    // get mu monopoles
    y.back()=state[index_mu_bg];
}

//============================================================================//
// get perturbed y^(1)_ell-vector (including all variables)
//============================================================================//
void yn_aniso_system::Get_y1_ell(double* state, int ell, vector<double> &y)
{
    // made routine independ of ordering
    y[0] = state[index_theta + ell];
    
    // get all yn monopole terms
    for (int n{0}; n<=pars.n_max; ++n)
        y[n+1] = state[index_y + n*n_FH + ell];
    
    // get mu monopoles
    y.back()=state[index_mu + ell];
}

//============================================================================//
double yn_aniso_system::Get_delta_g_0(double z, const vector<double> &y00, int col)
{
    double delta_g_0=0.0;
    
    if(col<0)
    {
        // all theta and yn contributions
        for (int n{0}; n<(int)y00.size()-1; ++n)
            delta_g_0+= FH_epsilon_S[n]*y00[n];
        
        // contribution from mu_bg
        delta_g_0+= FH_epsilon_S.back()*y00.back();
    }
    else delta_g_0=FH_epsilon_S[col];
    
    return delta_g_0;
}

//============================================================================//
double yn_aniso_system::Get_theta_eq(double z, const vector<double> &y00, int col)
{
    double thetae_eq=0.0;
    
    if(col<0)
    {
        // all theta and yn contributions
        for (int n{0}; n<(int)y00.size()-1; ++n)
            thetae_eq+= FH_eta_S[n]*y00[n];
        
        // contribution from mu_bg
        thetae_eq+= FH_eta_S.back()*y00.back();
    }
    else thetae_eq=FH_eta_S[col];

    return thetae_eq;
}

//============================================================================//
void yn_aniso_system::SD_vector_update(double z, double* state, int col)
{
    // always reset all jacobian terms
    for(int i=0; i<pars.n_max+3; i++)
    {
        db_vec_p[i]=db_vec_v[i]=0.0;
        dQ1_vec[i]=dS1_dz[i]=0.0;
        dD0[i]=0.0;
    }

    // update all required SD related terms
    if(col<0)
    {
        // always reset all source vectors
        for(int i=0; i<pars.n_max+3; i++)
        {
            b_vec_p[i]=b_vec_v[i]=0.0;
            Q0_vec[i]=Q1_vec[i]=0.0;
            MDS_y00[i]=D0[i]=0.0;
        }

        // SD vectors background and perturbed level
        Get_y0_0  (state, y00);
        Get_y1_ell(state, 0, y10);
        
        // Kompaneets matrix terms + DC/BR em
        MT_y00 = M_dot_V(Thermalization_matrix, y00);
        MT_y10 = M_dot_V(Thermalization_matrix, y10);
        
        // compute boosting terms
        if(pars.Potential_driving || pars.Doppler_driving)
        {
            MB_y00 = M_dot_V(Boost_matrix, y00); // == MB * y^(0)

            if(pars.Potential_driving) b_vec_p=MB_y00;
            if(pars.Doppler_driving  ) b_vec_v=MB_y00;
        }
        
        // this adds the standard temperature and potential driving terms
        b_vec_p[0]+=1.0;
        b_vec_v[0]+=1.0;
        
        if(pars.perturbed_therm_em)
        {
            D0[0]    =  bg.aT *state[index_mu_bg];
            D0.back()= -bg.amu*state[index_mu_bg];
        }
        
        if(pars.perturbed_therm_sc)
        {
            MK_y00  = M_dot_V(Kompaneets_matrix, y00);
            MDS_y00 = M_dot_V(DopplerS_matrix  , y00);
        }
        
        //----------------------------------------------------------------------
        // Heating term going into the Y component only
        //----------------------------------------------------------------------
        // Comment: '-' from convention of heater / source terms
        // Comment: convert heating from d/dz to d/deta
        // Comment: 1/4 for conversion to Y source
        //----------------------------------------------------------------------
        Q0_vec[1] = -dQ_dz/bg.deta_dz/4.0;
        
        //source terms, return a vector in Yn basis
        for (int i=0; i<(int)dS_dz.size(); i++)
            Q0_vec[i]+=-dS_dz[i]/bg.deta_dz;
        
        if(pars.perturbed_heating)
        {
            double Phi     = state[index_phi    ];
            double vt_b    = state[index_v_b    ];
            double delta_dm = state[index_delta_dm];
            double delta_b  = state[index_delta_b ];
            double theta0   = state[index_theta   ];
            double ddelta_b = -kv*vt_b - 3.0*(((bg.kappa*(pv.del_rho_m0+4.0*pv.del_rho_r0)-kv*kv*Phi)/(3.0*bg.Hc)) + bg.Hc*pv.psi);

            // (a v_dm)'=a k Psi, so that the clock of the dark matter is ahead by a v_dm/k (here in sec)
            double dt_dm = state[index_v_dm]*bg.a/(kv*const_cl);

            Q1_vec[1] = -heater->eval_pert(bg, delta_dm, delta_b, pv.psi, dt_dm)/bg.deta_dz/4.0;
            
            dS1_dz=source->eval_pert(bg, theta0, delta_b, pv.psi, ddelta_b);
            for (int i=0; i<(int)dS1_dz.size(); i++)
                Q1_vec[i]+=-dS1_dz[i]/bg.deta_dz;

            // add term to S
            double Qdot_kappa=Q0_vec[1]/bg.dysc_deta; // == -dQ_dz/(4.0*bg.dysc_deta*bg.deta_dz);

            // version from earlier setup missed factor of 4
            // correct version with factor of 4! <--> use_fac4_Q0==true
            double fac=(use_fac4_Q0 ? 4.0 : 1.0);
            MDS_y00[1]-=fac*Qdot_kappa;
            if(pars.n_max>0) MDS_y00[2]-=-fac*Qdot_kappa;
        }
    }
    // jacobian derivative terms relating to background sources only
    else if(col>=index_theta_bg && col<=index_mu_bg)
    {
        int icol=col-index_theta_bg;

        // jacobian for distortion driving term
        for(int i{0}; i<pars.n_max+3; ++i)
        {
            if(pars.Potential_driving) db_vec_p[i]=Boost_matrix[i][icol];
            if(pars.Doppler_driving  ) db_vec_v[i]=Boost_matrix[i][icol];
        }

        // jacobian for perturbed emission term
        if(pars.perturbed_therm_em && col==index_mu_bg)
        {
            dD0[0]    =  bg.aT ;
            dD0.back()= -bg.amu;
        }
    }
        
    // jacobian for perturbed sourcing term
    if(pars.perturbed_heating)
    {
        double dQ1_dz=0.0;
        
        if(col==index_theta)
        {
            dS1_dz = source->eval_pert(bg, 1.0, 0, 0, 0, 1);
        }

        if(col==index_delta_dm)
        {
            dQ1_dz = heater->eval_pert(bg, 1.0, 0, 0, 0);
        }
        else if(col==index_v_dm)
        {
            dQ1_dz = heater->eval_pert(bg, 0, 0, 0, bg.a/(kv*const_cl));
        }
        else if(col==index_delta_b)
        {
            dQ1_dz = heater->eval_pert(bg, 0, 1.0, 0, 0);
            dS1_dz = source->eval_pert(bg, 0, 1.0, 0, 0, 1);
        }
        else if (col==index_v_b)
        {
            dS1_dz = source->eval_pert(bg, 0, 0, 0, -kv, 1);
        }else if (col==index_phi)
        {
            dS1_dz = source->eval_pert(bg, 0, 0, 0, 3.0*(kv*kv)/(3.0*bg.Hc), 1);
        }
        else if(pv.dpsi!=0.0)
        {
            dQ1_dz = heater->eval_pert(bg, 0, 0, pv.dpsi, 0);
            dS1_dz = source->eval_pert(bg, 0, 0, pv.dpsi, -3.0*bg.Hc*pv.dpsi, 1);
        }
        
        // copy source into required vector
        dQ1_vec[1]=-dQ1_dz/bg.deta_dz/4.0;

        for (int i=0; i<(int)dS1_dz.size(); i++)
            dQ1_vec[i]+=-dS1_dz[i]/bg.deta_dz;
    }
}

//============================================================================//
// general function for adding potential terms
//============================================================================//
void yn_aniso_system::add_potential_terms_SD(double val, int ell, 
                                             const vector<double> &b,
                                             double *f)
{
    // yn and mu dipoles
    for (int i{0}; i<pars.n_max+2; ++i)
    {
        int SD_index = index_y + i*n_FH;

        f[SD_index+ell] += b[i+1]*val;
    }

    return;
}

//============================================================================//
// Psi terms
//============================================================================//
void yn_aniso_system::add_Psi_terms(double Psi,
                                    const vector<double> &b,
                                    double *f)
{
    double Hc =bg.Hc;
    
    f[index_phi       ] += Hc*Psi;
    f[index_v_dm      ] += kv*Psi;
    f[index_v_b       ] += kv*Psi;
    f[index_neutrino+1] += kv/3.0*Psi;
    f[index_theta   +1] += kv/3.0*Psi*b[0]; // b[0]==1.0 if correction excluded

    add_potential_terms_SD(kv/3.0*Psi, 1, b, f);
}
    
//============================================================================//
// Phi_dot terms
//============================================================================//
void yn_aniso_system::add_Phidot_terms(double Phidot,
                                       const vector<double> &b,
                                       double *f)
{
    f[index_delta_dm  ] += -3.0*Phidot;
    f[index_delta_b   ] += -3.0*Phidot;
    f[index_neutrino+0] += -Phidot;
    f[index_theta   +0] += -Phidot*b[0];    // b[0]==1.0 if correction excluded
    
    add_potential_terms_SD(-Phidot, 0, b, f);
}

//============================================================================//
// main ODE setup
//============================================================================//
void yn_aniso_system::def_ODE_full(int neq, double z, double* state, double *f)
{
    double Phi     = state[index_phi];
    double vt_dm   = state[index_v_dm];
    double delta_b = state[index_delta_b];
    double vt_b    = state[index_v_b];
    double theta0  = state[index_theta];

    //===========================================================================
    // standard equation part
    //===========================================================================
    // all terms related to Psi
    add_Psi_terms(pv.psi, b_vec_p, f);
    
    // Phi equation
    f[index_phi] += (bg.kappa*(pv.del_rho_m0+4.0*pv.del_rho_r0)-kv*kv*Phi)/(3.0*bg.Hc);

    // DM equations
    f[index_delta_dm] += -kv*vt_dm;
    f[index_v_dm    ] += -bg.Hc*vt_dm;

    // baryon equations
    f[index_delta_b] += -kv*vt_b;
    f[index_v_b    ] += -bg.Hc*vt_b+kv*bg.sig_s2*delta_b;

    // add all terms from Phi
    add_Phidot_terms(f[index_phi], b_vec_p, f);
    
    // all Liouville terms for nu and photons
    add_Liouville_terms(kv, bg.eta, state, f, index_neutrino, n_neutrino);
    add_Liouville_terms(kv, bg.eta, state, f, index_theta, n_theta);
    add_Liouville_terms(kv, bg.eta, state, f, index_theta_P, n_theta);

    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_terms(bg, state, f, pars.include_pol, index_v_b, index_theta, index_theta_P, n_theta);

    //===========================================================================
    // SD equations
    //===========================================================================
    // Homogeneous part
    //---------------------------------------------------------------------------
    // Thermalization terms for y full vector
    //---------------------------------------------------------------------------
    for (int i{0}; i<pars.n_max+3; ++i)
        f[index_theta_bg+i] += bg.dysc_deta*MT_y00[i];

    // add heating/source to background spectral distortion equations
    // Q0_vec has same structure as in simple yn_system
    // [theta_bg, y_0_bg, y_1_bg, ..., y_n_max_bg, mu_bg]
    for (int i{0}; i<(int)Q0_vec.size(); i++)
        f[index_theta_bg+i] += Q0_vec[i];

    //---------------------------------------------------------------------------
    // inhomogeneous part [comment: this neglects and correction to theta]
    //---------------------------------------------------------------------------
    // yn and mu monopole terms
    //---------------------------------------------------------------------------
    for (int i{0}; i<pars.n_max+2; ++i)
    {
        int iy10=i+1;
        int SD_index = index_y + i*n_FH;

        // normal propagation and Thomson terms
        add_Liouville_terms(kv, bg.eta, state, f, SD_index, n_FH);
        add_Thomson_terms_SD(bg.dtau_deta, state, f, SD_index, n_FH);

        // Thermalization terms for distortion monopoles [== MK y^(1) + D^(1)]
        f[SD_index+0] += bg.dysc_deta*MT_y10[iy10];

        // Doppler driving term
        f[SD_index+1] += bg.dtau_deta*b_vec_v[iy10]*vt_b/3.0;

        if(pars.perturbed_therm_em) // == (delta_b+psi+theta0) D^(0)
            f[SD_index+0] += bg.dysc_deta * (delta_b+pv.psi+theta0) * D0[iy10];

        if(pars.perturbed_therm_sc)  // == (delta_b+psi) MK y^(0)
            f[SD_index+0] += bg.dysc_deta * (delta_b+pv.psi) * MK_y00[iy10];

        if(pars.perturbed_therm_sc || pars.perturbed_heating) // == theta0 * (MD y^(0) - S^(0))
            f[SD_index+0] += bg.dysc_deta * theta0 * MDS_y00[iy10];
    }

    //---------------------------------------------------------------------------
    // perturbed heating term (if set)
    //---------------------------------------------------------------------------
    // Apply heating/sourcing only to perturbation equations, not background
    // Q1_vec[0] -> theta perturbations (added below if activated)
    // Q1_vec[1...n_max+1] -> y_n monopole perturbations
    // Q1_vec.back() -> mu perturbations
    //---------------------------------------------------------------------------
    for (int i{0}; i<(int)Q1_vec.size()-2; ++i)     // subtract theta and mu
        f[index_y + i*n_FH] += Q1_vec[i+1];         // Add to monopole of each y_n
    f[index_mu] += Q1_vec.back();                   // Add to mu monopole

    //---------------------------------------------------------------------------
    // add corrections to standard system
    //---------------------------------------------------------------------------
    if(pars.corr_Theta)
    {
        throw_error("yn_aniso_system::def_ODE_full", "need to check!", 10);
//
//        // Thermalization terms theta0
//        f[index_theta+0] += bg.dysc_deta*MT_y10[0];
//
//        // correction to velocity equation to balance corresponding source
//        f[index_v_b] += bg.dtau_deta/bg.R*(-4.0*b_vec_v[0]/3.0*vt_b);
//
//        // possible sourcing corrections
//        f[index_theta] += Q1_vec[0];
    }
    
    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void yn_aniso_system::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    double Phi     = state[index_phi];
    double delta_b = state[index_delta_b];
    double vt_b    = state[index_v_b];
    double theta0  = state[index_theta];

    //===========================================================================
    // standard equations
    //===========================================================================
    add_Psi_terms(pv.dpsi, b_vec_p, f);           // this also evaluates SD terms

    if(col==index_phi)
    {
        f[index_phi] +=-kv*kv/(3.0*bg.Hc);
    }
    else if(col==index_delta_dm)
    {
        f[index_phi] +=bg.kappa*bg.rho_dm/(3.0*bg.Hc);
    }
    else if(col==index_v_dm)
    {
        f[index_delta_dm] +=-kv;
        f[index_v_dm    ] +=-bg.Hc;
    }
    else if(col==index_delta_b)
    {
        f[index_phi] +=bg.kappa*bg.rho_b/(3.0*bg.Hc);
        f[index_v_b] +=kv*bg.sig_s2;
    }
    else if(col==index_v_b)
    {
        f[index_delta_b] +=-kv;
        f[index_v_b] +=-bg.Hc;
    }
    else if(col==index_neutrino+0)
    {
        f[index_phi] +=bg.kappa*4.0*bg.rho_Nu/(3.0*bg.Hc);
    }
    else if(col==index_theta)
    {
        // Phi equation
        f[index_phi] +=bg.kappa*4.0*bg.rho_g/(3.0*bg.Hc);
    }

    // add all terms from Phi
    add_Phidot_terms(f[index_phi], b_vec_p, f);    // this also evaluates SD terms

    // all Liouville terms for nu and photons
    add_Liouville_jac_terms(kv, bg.eta, f, index_neutrino, n_neutrino, col);
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta, n_theta, col);
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta_P, n_theta, col);

    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_jac_terms(bg, f, pars.include_pol, index_v_b, index_theta, index_theta_P, n_theta, col);
    
    //===========================================================================
    // SD specific equations
    //===========================================================================
    // Homogeneous derivatives
    //---------------------------------------------------------------------------
    if(col>=index_theta_bg && col<=index_mu_bg)
    {
        // potential terms
        add_Psi_terms(pv.psi, db_vec_p, f);
        
        double phi_prime=(bg.kappa*(pv.del_rho_m0+4.0*pv.del_rho_r0)-kv*kv*Phi)/(3.0*bg.Hc);
        phi_prime+=bg.Hc*pv.psi;
        add_Phidot_terms(phi_prime, db_vec_p, f);

        // monopole term for each y_i
        int iy00 = col-index_theta_bg;
        
        //-----------------------------------------------------------------------
        // homogeneous equations
        //-----------------------------------------------------------------------
        for(int i{0}; i<pars.n_max+3; ++i)
            f[index_theta_bg+i] += bg.dysc_deta*Thermalization_matrix[i][iy00];
        
        //-----------------------------------------------------------------------
        // inhomogeneous equations
        //-----------------------------------------------------------------------
        for(int i{0}; i<pars.n_max+2; ++i)
        {
            int iy10=i+1;
            int SD_index = index_y + i*n_FH;
            
            // Doppler driving term
            f[SD_index+1] += bg.dtau_deta*db_vec_v[iy10]*vt_b/3.0;
            
            if(pars.perturbed_therm_em) // == (delta_b+psi+theta0) D^(0)
                f[SD_index+0] += bg.dysc_deta * (delta_b+pv.psi+theta0) * dD0[iy10];
            
            if(pars.perturbed_therm_sc) // == (delta_b+psi) MK y^(0) + theta0 * (MD y^(0) - S^(0))
            {
                f[SD_index+0] += bg.dysc_deta * (delta_b+pv.psi) * Kompaneets_matrix[iy10][iy00];
                f[SD_index+0] += bg.dysc_deta * theta0           * DopplerS_matrix  [iy10][iy00];
            }
        }
    }
    //---------------------------------------------------------------------------
    // inhomogeneous derivatives with respect to standard variable
    //---------------------------------------------------------------------------
    for (int i{0}; i<pars.n_max+2; ++i)
    {
        int iy10=i+1;
        int SD_index = index_y + i*n_FH;
        
        // Doppler driving term
        if(col==index_v_b)
            f[SD_index+1] += bg.dtau_deta*b_vec_v[iy10]/3.0;

        if(pars.perturbed_therm_em) // == (delta_b+psi+theta0) D^(0)
        {
            if(col==index_theta || col==index_delta_b)
                f[SD_index+0] += bg.dysc_deta * D0[iy10];
            
            if(pv.dpsi!=0.0)
                f[SD_index+0] += bg.dysc_deta * pv.dpsi * D0[iy10];
        }
        if(pars.perturbed_therm_sc)  // == (delta_b+psi) MK y^(0)
        {
            if(col==index_delta_b)
                f[SD_index+0] += bg.dysc_deta * MK_y00[iy10];

            if(pv.dpsi!=0.0)
                f[SD_index+0] += bg.dysc_deta * pv.dpsi * MK_y00[iy10];
        }

        if(pars.perturbed_therm_sc || pars.perturbed_heating) // == theta0 * (MD y^(0) - S^(0))
            if(col==index_theta)
                f[SD_index+0] += bg.dysc_deta * MDS_y00[iy10];

        //---------------------------------------------------------------------------
        // perturbed heating term (if set)
        //---------------------------------------------------------------------------
        if(pars.perturbed_heating)
            f[SD_index+0] += dQ1_vec[iy10];         // Add to monopole of each y_n
    }

    //---------------------------------------------------------------------------
    // inhomogeneous derivatives for distortion variables
    //---------------------------------------------------------------------------
    for (int i{0}; i<pars.n_max+2; ++i)
    {
        int iy10=i+1;
        int SD_index = index_y + i*n_FH;

        // normal propagation and Thomson terms [comment: col is checked internally]
        add_Liouville_jac_terms(kv, bg.eta, f, SD_index, n_FH, col);
        add_Thomson_jac_terms_SD(bg.dtau_deta, state, f, SD_index, n_FH, col);

        // check which yn1 does col correspond to
        for(int j=0; j<pars.n_max+2; j++)
        {
            int iyn1=j+1;
            int ell=col-(index_y + j*n_FH);
            // only if ell == 0 --> do derivative
            if(ell==0) f[SD_index+0] += bg.dysc_deta*Thermalization_matrix[iy10][iyn1];
        }
    }

    //---------------------------------------------------------------------------
    // add corrections to standard system
    //---------------------------------------------------------------------------
    if(pars.corr_Theta){}

    return;
}

//============================================================================//
void yn_aniso_system::def_ODE(int neq, double z, double* state, double *f, int col)
{
    background_update(z);
    algebraic_update(z, state, col);
    SD_vector_update(z, state, col);

    for (int i{0}; i<neq; ++i) f[i] = 0.0;

    if (col < 0 || num_jac == 1) def_ODE_full(neq, z, state, f);
    else def_ODE_jac(neq, z, state, f, col);

    for (int i{0}; i<neq; ++i) f[i] *= bg.deta_dz;
}

//============================================================================//
// sources for LOS
//============================================================================//
void yn_aniso_system::j_source_update()
{
    if (j_update_z == _state.z) return;
    
    j_update_z = _state.z;

    double delta_b  = _state.y[index_delta_b];
    double theta_0  = _state.y[index_theta+0];

    double phi_prime = _state.dy[index_phi]/bg.deta_dz;
    
    double del_rho_r2_prime=(bg.rho_g *_state.dy[index_theta   +2]
                            +bg.rho_Nu*_state.dy[index_neutrino+2])/bg.deta_dz;
    
    double psi_prime = -8.0*bg.kappa/kv/kv*(-2.0*pv.del_rho_r2*bg.Hc
                                                   +del_rho_r2_prime) - phi_prime;

    // get quadrupole y-vector
    vector<double> y12(pars.n_max+3, 0.0);
    Get_y1_ell(&_state.y[0], 2, y12);
    
    // all source vectors are being set here. No need to reset them
    for (int n{0}; n<pars.n_max+3; ++n)
    {
        //---------------------------------------------------------------------------------------
        // standard terms but with generalized potential driving
        //---------------------------------------------------------------------------------------
        j00_source_y[n] = y10[n];
        j00_source_y[n] += (pv.psi + (psi_prime - phi_prime)/bg.dtau_deta)*b_vec_p[n];
        
        //---------------------------------------------------------------------------------------
        // new terms from scattering
        //---------------------------------------------------------------------------------------
        // scattering of the present distortions [will be small at relevant times...]
        j00_source_y[n] += bg.theta_cmb * MT_y10[n];

        // perturbed emission terms
        if(pars.perturbed_therm_em)
            j00_source_y[n] += bg.theta_cmb * (delta_b+pv.psi+theta_0) * D0[n];

        // perturbed scattering terms [dQ_z is neglected internally when pert heating is off]
        if(pars.perturbed_therm_sc)
            j00_source_y[n] += bg.theta_cmb * (delta_b+pv.psi) * MK_y00[n];
        
        if(pars.perturbed_therm_sc || pars.perturbed_heating) // == theta0 * (MD y^(0) - S^(0))
            j00_source_y[n] += bg.theta_cmb * theta_0 * MDS_y00[n];

        // perturbed heating / sourcing
        if(pars.perturbed_heating) j00_source_y[n] += Q1_vec[n];

        //---------------------------------------------------------------------------------------
        // standard terms but with generalized Doppler driving
        //---------------------------------------------------------------------------------------
        j10_source_y[n] = _state.y[index_v_b]*b_vec_v[n];

        //---------------------------------------------------------------------------------------
        // quadrupole term
        //---------------------------------------------------------------------------------------
        j20_source_y[n] = y12[n]/2.0;
        
        if(n==0) // add temperature polarization terms
            j20_source_y[0] += (_state.y[index_theta_P] + _state.y[index_theta_P+2])/2.0;
    }

    // E sources are computed directly below. [comment: had to make sure not to drop the theta terms]
    j00_source_r = r_converter.convert_w_theta(j00_source_y);
    j10_source_r = r_converter.convert_w_theta(j10_source_y);
    j20_source_r = r_converter.convert_w_theta(j20_source_y);
    
    // multiply by visiblity [comment: r-basis vector usually has a different size that the computation basis vector...]
    for (int n{0}; n<(int)j00_source_r.size(); ++n)
    {
        j00_source_r[n]*=bg.g_visi;
        j10_source_r[n]*=bg.g_visi;
        j20_source_r[n]*=bg.g_visi;
    }
}

//============================================================================//
double yn_aniso_system::get_j_00_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    j_source_update();

    if(r_converter.Get_rmax()!=6)
        throw_error("yn_aniso_system::get_j_00_source", "check converter", 40);
    
    if (req == T ) return j00_source_r[0];
    if (req == y ) return j00_source_r[1];
    if (req == r1) return j00_source_r[2];
    if (req == r2) return j00_source_r[3];
    if (req == r3) return j00_source_r[4];
    if (req == r4) return j00_source_r[5];
    if (req == r5) return j00_source_r[6];
    if (req == r6) return j00_source_r[7];
    if (req == mu) return j00_source_r[8];
    
    return 0.0;
}

//============================================================================//
double yn_aniso_system::get_j_10_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    j_source_update();

    if(r_converter.Get_rmax()!=6)
        throw_error("yn_aniso_system::get_j_10_source", "check converter", 40);
    
    if (req == T ) return j10_source_r[0];
    if (req == y ) return j10_source_r[1];
    if (req == r1) return j10_source_r[2];
    if (req == r2) return j10_source_r[3];
    if (req == r3) return j10_source_r[4];
    if (req == r4) return j10_source_r[5];
    if (req == r5) return j10_source_r[6];
    if (req == r6) return j10_source_r[7];
    if (req == mu) return j10_source_r[8];
    
    return 0.0;
}

//============================================================================//
double yn_aniso_system::get_j_20_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    j_source_update();

    if(r_converter.Get_rmax()!=6)
        throw_error("yn_aniso_system::get_j_20_source", "check converter", 40);
    
    if (req == T ) return j20_source_r[0];
    if (req == y ) return j20_source_r[1];
    if (req == r1) return j20_source_r[2];
    if (req == r2) return j20_source_r[3];
    if (req == r3) return j20_source_r[4];
    if (req == r4) return j20_source_r[5];
    if (req == r5) return j20_source_r[6];
    if (req == r6) return j20_source_r[7];
    if (req == mu) return j20_source_r[8];

    return 0.0;
}

//============================================================================//
double yn_aniso_system::get_j_22_source(PS_request req)
{
    algebraic_update(_state.z, &_state.y[0], -1);

    if (req == E)
        return bg.g_visi*sqrt(6.0)*( _state.y[index_theta  +2]
                                    +_state.y[index_theta_P+0]
                                    +_state.y[index_theta_P+2])/2.0;

    return 0.0;
}

//============================================================================//
// setup some return of redshift info from solver
//============================================================================//
vector<string> yn_aniso_system::get_redshift_info_header()
{
    vector<string> dum;
    
//    dum.push_back("z");
//    dum.push_back("a=1/(1+z)");

    return dum;
}

vector<double> yn_aniso_system::get_redshift_info()
{
    vector<double> dum;
    
//    dum.push_back(bg.zv);
//    dum.push_back(1.0/(1.0+bg.zv));

    return dum;
}

//============================================================================//
//============================================================================//
