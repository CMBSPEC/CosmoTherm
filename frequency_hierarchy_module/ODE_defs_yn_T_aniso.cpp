//============================================================================//
// Author: Jens Chluba (Feb 2026)
// Last modification: Dec 2026
// University of Manchester
// All rights reserved.
//============================================================================//
// Sara Evangelista (Feb 2026)
// Photon-conversion perturbations, multipole-dependent source terms, 
// associated Jacobian treatment, and power-spectrum source calculations.
//============================================================================//
// This system more consistently captures the evolution towards equilibrium.
// It also allow accounting for temperature corrections induced by distortions
// in the presence of partial thermalization. It is based on 'yn_aniso_system'
//
//============================================================================//
// Added gauge correction to DC/BR term https://arxiv.org/abs/2611.38173 [WH+JC]

#include "freq_hierarchy.hpp"
#include "Source_functions.hpp"
#include "Initial_conditions.h"
#include "ODE_defs.hpp"
#include "ODE_defs_aniso.hpp"
#include "ODE_defs_yn_T_aniso.hpp"
#include "Cosmos.h"
#include <numeric>

//============================================================================//
//
// yn aniso setup
//
//============================================================================//
yn_T_aniso_system::yn_T_aniso_system(Cosmos* cosm_ptr, double k_in, yn_T_aniso_system_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;
    pars.include_pol=1;         // currently always assumes polarization is added
    heater = new No_heating{};
    source = new No_Source{pars.n_max};

    k_Mpc=k_in;
    kv=k_in/const_Mpc;
    n_neutrino=max(pars.ell_max_nu, 4)+1;
    n_theta   =max(pars.ell_max_T , 4)+1;
    n_FH      =max(pars.ell_max_FH, 4)+1;
    n_FH_shared=min(n_theta,n_FH);

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    xc_functions.init(*cosm_ptr, pars.xc_treatment);

    if(pars.xc_treatment=="xc_corr")
        cout << " yn_T_aniso_system:: Note that the 'xc_corr' currently does not ensure the"
             << " gauge-invariance of the DC/BR emission terms (see https://arxiv.org/abs/2611.38173)"
             << endl;

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
    set_solver_acc(); // improved settings for solver precision

    //========================================================================//
    // load precomputed mixing matrices
    //========================================================================//
    Kompaneets_matrix = FH_read_MK_matrix(pars.n_max); // COMMENT: MK_mod
    Thermalization_matrix=Kompaneets_matrix;
    //FH_show_matrix(Kompaneets_matrix); wait_f_r();

    Boost_matrix = FH_read_MB_matrix(pars.n_max);
    //FH_show_matrix(Boost_matrix);  wait_f_r();

    // MOK=MB MK - MK MB
    BK_matrix=Boost_matrix;
    KD_matrix=Kompaneets_matrix;

    vector<double> av(pars.n_max+3, 0), bv(pars.n_max+3, 0);
    for(int c=0; c<pars.n_max+3; c++)
    {
        for(int r=0; r<pars.n_max+3; r++)
        {
            av[r]=Kompaneets_matrix[r][c];
            bv[r]=Boost_matrix     [r][c];
        }
        
        vector<double> dumv1=M_dot_V(Boost_matrix, av);
        vector<double> dumv2=M_dot_V(Kompaneets_matrix, bv);
        for(int r=0; r<pars.n_max+3; r++)
        {
            BK_matrix[r][c]=dumv1[r]-dumv2[r];

            if(!pars.perturbed_therm_sc) KD_matrix[r][c]=0.0;
        }
    }

    av.clear(); bv.clear();
    //FH_show_matrix(BK_matrix); wait_f_r();
    //FH_show_matrix(KB_matrix); wait_f_r();

    if(pars.perturbed_therm_em && pars.correct_gauge_xc)
    {
        // Gauge correction: D/x_c maps the mu coefficient to the G and mu rows.
        vector<double> emission_column(pars.n_max+3, 0.0);
        emission_column.front()=FH_constants::gamma_T;
        emission_column.back()=-FH_constants::gamma_N;
        const auto boosted_column=M_dot_V(Boost_matrix, emission_column);
        emission_commutator.assign(pars.n_max+3, vector<double>(pars.n_max+3));
        for(int row=0; row<pars.n_max+3; ++row)
            for(int col=0; col<pars.n_max+3; ++col)
                emission_commutator[row][col]=(col==pars.n_max+2 ? boosted_column[row] : 0.0)
                                               - emission_column[row]*Boost_matrix.back()[col];
        emission_temperature_y00.resize(pars.n_max+3);
    }

    // matrix for kinematic corrections
    kinBoost_matrix=Boost_matrix;
    for(int r=0; r<pars.n_max+3; r++)
        for(int c=0; c<pars.n_max+3; c++)
            kinBoost_matrix[r][c]= (r==c ? 1.0 : 0) - Boost_matrix[r][c];
            
    //========================================================================//
    // other memory
    //========================================================================//
    y00.resize(pars.n_max+3, 0.0);
    y10.resize(pars.n_max+3, 0.0);
    y11.resize(pars.n_max+3, 0.0);
    y12.resize(pars.n_max+3, 0.0);

    // scattering and boosting terms
    MT_y00.resize(pars.n_max+3, 0.0);
    MT_y10.resize(pars.n_max+3, 0.0);
    MB_y00.resize(pars.n_max+3, 0.0);
    MBK_y00.resize(pars.n_max+3, 0.0);
    Memsc_y00.resize(pars.n_max+3, 0.0);

    // perturbed heating terms
    C0.resize(pars.n_max+3, 0.0);
    
    // driving terms
    b_vec_p.resize(pars.n_max+3, 0.0); b_vec_v.resize(pars.n_max+3, 0.0);
    db_vec_p=b_vec_p; db_vec_v=b_vec_v;

    // heating terms
    Q0_vec.resize(pars.n_max+3, 0.0);
    Q1_vec.resize(pars.n_max+3, 0.0);
    dQ1_vec.resize(pars.n_max+3, 0.0);
    
    S0_vec.resize(pars.n_max+3, 0.0);

    S1_vec.resize(n_FH, vector<double>(pars.n_max+3, 0.0));
    dS1_vec.resize(n_FH, vector<double>(pars.n_max+3, 0.0));
    
    dS_dz.resize(pars.n_max+3, 0.0);
    dS1_dz.resize(pars.n_max+3, 0.0);
    kin_MT_y00.resize(pars.n_max+3, 0.0);
    kin_Q0.resize(pars.n_max+3, 0.0);
    kin_S0.resize(pars.n_max+3, 0.0);

    //========================================================================//
    // for sources
    //========================================================================//
    j00_source_y.resize(pars.n_max+3, 0.0);
    j10_source_y.resize(pars.n_max+3, 0.0);
    j20_source_y.resize(pars.n_max+3, 0.0);

    //============================================================================//
    // call function that print the D(x) coefficients in a different basis
    // for the dark photon conversion case only
    //============================================================================//
    //change_basis_D(scattering_basis); exit(0);
}

//============================================================================//
void yn_T_aniso_system::clear_all_vectors()
{
    y00.clear(); y10.clear(); y11.clear(); y12.clear();
    
    MT_y00.clear(); MT_y10.clear();
    MB_y00.clear(); MBK_y00.clear();
    Memsc_y00.clear();
    C0.clear();
    
    b_vec_p.clear(); b_vec_v.clear();
    db_vec_p.clear(); db_vec_v.clear();

    Q0_vec.clear();
    Q1_vec.clear(); dQ1_vec.clear();

    S0_vec.clear();
    S1_vec.clear(); dS1_vec.clear();

    dS_dz.clear(); dS1_dz.clear();
    kin_MT_y00.clear(); kin_Q0.clear(); kin_S0.clear();

    j00_source_y.clear(); j10_source_y.clear(); j20_source_y.clear();
    j00_source_r.clear(); j10_source_r.clear(); j20_source_r.clear();

    Kompaneets_matrix.clear(); Boost_matrix.clear();
    BK_matrix.clear();
    Thermalization_matrix.clear();
    KD_matrix.clear();
    kinBoost_matrix.clear();
}

//============================================================================//
int yn_T_aniso_system::set_indices_standard_part(int counter, string label)
{
    //========================================================================//
    // standard perturbed variables
    //========================================================================//
    index_map["phi"     +label] = counter++;
    index_map["delta_dm"+label] = counter++;
    index_map["v_dm"    +label] = counter++;
    index_map["delta_b" +label] = counter++;
    index_map["v_b"     +label] = counter++;

    for (int ell{0}; ell<n_theta; ++ell)
        index_map["theta"+label+"_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_theta; ++ell)
        index_map["thetaP"+label+"_" + to_string(ell)] = counter++;

    for (int i{0}; i<n_neutrino; ++i)
        index_map["nu"+label+"_" + to_string(i)] = counter++;

    return counter;
}

//============================================================================//
int yn_T_aniso_system::set_indices()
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
    // standard perturbed variables
    //========================================================================//
    counter=set_indices_standard_part(counter);

    //========================================================================//
    // corrections to standard perturbed variables
    //========================================================================//
    counter=set_indices_standard_part(counter, "_corr");

    //========================================================================//
    // perturbed distortion variables
    //========================================================================//
    for (int n{0}; n<=pars.n_max; ++n)
        for (int ell{0}; ell<n_FH; ++ell)
            index_map["y_" + to_string(n) + "_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_FH; ++ell)
        index_map["mu_" + to_string(ell)] = counter++;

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
    index_theta = index_map["theta_0"];
    index_theta_P = index_map["thetaP_0"];
    
    // shift to corrected hierarchy setup
    shift_corr = index_map["phi_corr"]-index_map["phi"];
    
    // distortion variables
    index_y = index_map["y_0_0"];
    index_mu = index_map["mu_0"];

    return counter;
}

//============================================================================//

//============================================================================//

void yn_T_aniso_system::set_solver_acc_standard_part(double fac, int shift)
{
    // potential, delta and v parts
    FH_ODE_def::set_abs_tol(index_phi     +shift, fac*1.0e-5);
    FH_ODE_def::set_abs_tol(index_delta_dm+shift, fac*1.0e-5);
    FH_ODE_def::set_abs_tol(index_v_dm    +shift, fac*1.0e-5);
    FH_ODE_def::set_abs_tol(index_delta_b +shift, fac*1.0e-5);
    FH_ODE_def::set_abs_tol(index_v_b     +shift, fac*1.0e-5);

    // main photon parts
    for(int ell=0; ell<=min(4, n_theta); ell++)
    {
        FH_ODE_def::set_abs_tol(index_theta  +shift+ell, fac*1.0e-5);
        FH_ODE_def::set_abs_tol(index_theta_P+shift+ell, fac*1.0e-5);
    }

    // main neutrino parts
    for(int ell=0; ell<=min(4, n_neutrino); ell++)
    {
        FH_ODE_def::set_abs_tol(index_neutrino+shift+ell, fac*1.0e-5);
    }
}

//============================================================================//
void yn_T_aniso_system::set_solver_acc()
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

    // standard variables
    set_solver_acc_standard_part(1.0, 0);
    
    // corrections to standard variables
    set_solver_acc_standard_part(1.0e-5, shift_corr);

    // main distortion parts
    for(int ell=0; ell<=min(4, n_FH); ell++)
    {
        FH_ODE_def::set_abs_tol(index_y +ell, 1.0e-12);
        FH_ODE_def::set_abs_tol(index_mu+ell, 1.0e-12);
    }
}

//============================================================================//
void yn_T_aniso_system::set_initial_spectrum(double z)
{
    if(!pars.initial_distortion) return;

    background_update(z);

    const auto add_initial_spectrum = [this](const vector<double> &yin, const vector<double> &MByin)
    {
        for(int iy=0; iy<pars.n_max+3; iy++)
        {
            _state.y[index_theta_bg+iy]+=yin[iy];

            int SD_index = (iy==0 ? index_theta+shift_corr : index_y + (iy-1)*n_FH);
            const int multipoles = iy==0 ? n_theta : n_FH_shared;
            for(int ell=0; ell<multipoles; ell++)
                _state.y[SD_index+ell]+=_state.y[index_theta+ell]*MByin[iy];
        }
    };

    vector<double> yin=heater->y_initial(bg, pars.n_max);
    vector<double> MByin=M_dot_V(Boost_matrix, yin);

    theta_bar=yin[0];
    add_initial_spectrum(yin, MByin);

    yin=source->y_initial(bg, pars.n_max);
    MByin=M_dot_V(Boost_matrix, yin);

    theta_bar+=yin[0];
    add_initial_spectrum(yin, MByin);

    return;
}

//============================================================================//
double yn_T_aniso_system::check_Dz(double z)      // check what Dz ODE_def signals
{
    background_update(z);

    return min(heater->suggested_Dzabs(bg), source->suggested_Dzabs(bg));
}

//============================================================================//
void yn_T_aniso_system::set_adiabatic(double z)
{
    double ktau = k_Mpc*splines->eta(z);
    
    // standard perturbation part [which also resets all equations]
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
void yn_T_aniso_system::background_update(double z)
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

    // TODO: add better treatement for xc_corr case [JC]
    if(pars.perturbed_therm_em && pars.correct_gauge_xc)
        xc_response=xc_functions.get_x_crit_response(z);
    
    //----------------------------------------------------------------------
    // only update modified terms
    //----------------------------------------------------------------------
    Thermalization_matrix    [0].back()=Kompaneets_matrix    [0].back()+bg.aT ;
    Thermalization_matrix.back().back()=Kompaneets_matrix.back().back()-bg.amu;
    //FH_show_matrix(Thermalization_matrix); wait_f_r();
    
    if(pars.perturbed_therm_sc && pars.perturbed_therm_em)
    {
        KD_matrix    [0].back()=Kompaneets_matrix    [0].back()+bg.aT ;
        KD_matrix.back().back()=Kompaneets_matrix.back().back()-bg.amu;
    }
    else if(pars.perturbed_therm_em)
    {
        KD_matrix    [0].back()= bg.aT ;
        KD_matrix.back().back()=-bg.amu;
    }

    //----------------------------------------------------------------------
    // update sources
    //----------------------------------------------------------------------
    // update heating term
    dQ_dz=heater->eval(bg);
    
    // update photon source term
    dS_dz=source->eval(bg);
}

//============================================================================//
// treatment of DC/BR terms and gauge corrections [WH]
//============================================================================//
double yn_T_aniso_system::emission_rate_coefficient(int row) const
{
    if(row==0) return bg.aT;
    if(row==pars.n_max+2) return -bg.amu;
    return 0.0;
}

double yn_T_aniso_system::emission_temperature_term(int row, const double* mean) const
{
    const auto &commutator_row=emission_commutator[row];
    return bg.xc*std::inner_product(commutator_row.begin(), commutator_row.end(), mean, 0.0)
           + xc_response.temperature*emission_rate_coefficient(row)*mean[pars.n_max+2];
}

double yn_T_aniso_system::emission_ion_term(int row, double mean_mu) const
{
    return xc_response.ions*emission_rate_coefficient(row)*mean_mu;
}

//============================================================================//
void yn_T_aniso_system::update_phi(double z, double kv,
                                   int shift, pert_vars &p,
                                   double* state, int col)
{
    p.ddphi = 0.0;
    
    if(shift > 0 && !pars.calc_corrs) return;
        
    if(col<0)
    {
        double phi      = state[index_phi     +shift  ];
        double delta_dm = state[index_delta_dm+shift  ];
        double delta_b  = state[index_delta_b +shift  ];
        double neut_0   = state[index_neutrino+shift+0];
        double theta_0  = state[index_theta         +0];

        if(shift > 0 && pars.kinematic_corrs)
        {
            // correct for initial reference temperature
            theta_0=p.epsilon1_0/4.0-4.0*theta_bar*theta_0;
            if(fabs(theta_0)<1.0e-15) theta_0=0;
        }
        
        p.del_rho_m0 = bg.rho_dm*delta_dm + bg.rho_b*delta_b;
        p.del_rho_r0 = bg.rho_g *theta_0  + bg.rho_Nu*neut_0;

        p.phi  = phi;
        p.dphi = (bg.kappa*(p.del_rho_m0+4.0*p.del_rho_r0)-kv*kv*p.phi)/(3.0*bg.Hc) + bg.Hc*p.psi;
    }
    else if(col == index_phi+shift)
    {
        p.ddphi = -(kv*kv)/(3.0*bg.Hc);
    }
    else if(col == index_delta_b+shift)
    {
        p.ddphi = (bg.kappa * bg.rho_b) / (3.0*bg.Hc);
    }
    else if(col == index_delta_dm+shift)
    {
        p.ddphi = (bg.kappa * bg.rho_dm) / (3.0*bg.Hc);
    }
    else if(col == index_theta && (shift==0 || !pars.kinematic_corrs))
    {
        p.ddphi = (4.0*bg.kappa * bg.rho_g) / (3.0*bg.Hc);
    }
    else if(col == index_neutrino+shift)
    {
        p.ddphi = (4.0*bg.kappa * bg.rho_Nu) / (3.0*bg.Hc);
    }
    // distortion parts
    else if(col>=0 && shift > 0 && pars.kinematic_corrs)
    {
        double  theta_0 = state[index_theta+0];
        double dtheta_0 = p.depsilon1_0/4.0;  // always set correctly
        if(col == index_theta) dtheta_0+=-4.0*theta_bar;

        // check if variable was actually used
        theta_0=p.epsilon1_0/4.0-4.0*theta_bar*theta_0;
        if(fabs(theta_0)<1.0e-15) dtheta_0=0;
        
        p.ddphi = (4.0*bg.kappa * bg.rho_g * dtheta_0) / (3.0*bg.Hc);
    }

    if(col>=0 && p.dpsi!=0.0)
    {
        p.ddphi+= bg.Hc*p.dpsi;
    }
}

//============================================================================//
void yn_T_aniso_system::update_psi(double z, double kv,
                                   int shift, pert_vars &p,
                                   double* state, int col)
{
    p.dpsi = 0.0;

    if(shift > 0 && !pars.calc_corrs) return;
        
    if(col<0)
    {
        double phi      = state[index_phi     +shift  ];
        double neut_2   = state[index_neutrino+shift+2];
        double theta_2  = state[index_theta         +2];

        if(shift > 0 && pars.kinematic_corrs)
        {
            // correct for initial reference temperature
            theta_2=p.epsilon1_2/4.0-4.0*theta_bar*theta_2;
            if(fabs(theta_2)<1.0e-15) theta_2=0;
        }
        
        p.del_rho_r2 = bg.rho_g *theta_2  + bg.rho_Nu*neut_2;
        p.psi = -8.0*bg.kappa/kv/kv*p.del_rho_r2 - phi;
    }
    else if(col==index_phi+shift)
    {
        p.dpsi = -1.0;
    }
    else if(col==index_theta+2 && (shift==0 || !pars.kinematic_corrs))
    {
        p.dpsi = -8.0*bg.kappa/kv/kv*bg.rho_g;
    }
    else if(col==index_neutrino+shift+2)
    {
        p.dpsi = -8.0*bg.kappa/kv/kv*bg.rho_Nu;
    }
    // distortion parts
    else if(col>=0 && shift > 0 && pars.kinematic_corrs)
    {
        double  theta_2 = state[index_theta+2];
        double dtheta_2 = p.depsilon1_2/4.0;  // always set correctly
        if(col == index_theta+2) dtheta_2+=-4.0*theta_bar;

        // check if variable was actually used
        theta_2=p.epsilon1_2/4.0-4.0*theta_bar*theta_2;
        if(fabs(theta_2)<1.0e-15) dtheta_2=0;
        
        p.dpsi = -8.0*bg.kappa/kv/kv*bg.rho_g* dtheta_2;
    }
}

//============================================================================//
void yn_T_aniso_system::algebraic_update(double z, double* state, int col)
{
    // standard perturbations
    update_psi(z, kv, 0, pv, state, col);
    update_phi(z, kv, 0, pv, state, col);
}

//============================================================================//
// Separate the perturbed algebraic update to avoid circular dependencies
// SD_vector_update needs the parameters to be updated to compute perturbations
// to the gamma for the dark photon source algebraic_update_pert need the epsilon
// parameters to be updated, which are computed in SD_vector_update
//============================================================================//
void yn_T_aniso_system::algebraic_update_pert(double z, double* state, int col)
{
    // corrections to standard perturbations
    update_psi(z, kv, shift_corr, del_pv, state, col);
    update_phi(z, kv, shift_corr, del_pv, state, col);
}

//============================================================================//
// get background y^(0)-vector (including all variables)
//============================================================================//
void yn_T_aniso_system::Get_y0_0(double* state, vector<double> &y)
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
void yn_T_aniso_system::Get_y1_ell(double* state, int ell, vector<double> &y)
{
    // made routine independ of ordering
    y[0] = state[index_theta+shift_corr + ell];
    
    // get all yn monopole terms
    for (int n{0}; n<=pars.n_max; ++n)
        y[n+1] = state[index_y + n*n_FH + ell];
    
    // get mu monopoles
    y.back()=state[index_mu + ell];
}

//============================================================================//
double yn_T_aniso_system::Get_FH_epsilon_S(int iy)
{
    return (iy < pars.n_max+2 ? FH_epsilon_S[iy] : FH_epsilon_S.back());
}

//============================================================================//
double yn_T_aniso_system::Get_epsilon(const vector<double> &yell)
{
    double epsilon_ell=0.0;
    
    // all theta and yn contributions
    for (int n{0}; n<(int)yell.size(); ++n)
        epsilon_ell+= Get_FH_epsilon_S(n)*yell[n];
    
    return epsilon_ell;
}

//============================================================================//
void yn_T_aniso_system::SD_vector_update(double z, double* state, int col)
{
    // always reset all jacobian terms
    for(int i=0; i<pars.n_max+3; i++)
    {
        db_vec_p[i]=db_vec_v[i]=0.0;
        dQ1_vec [i]=dS1_dz  [i]=0.0;

        for (int ell=0; ell<n_FH; ell++) { dS1_vec[ell][i]=0.0; }
    }

    del_pv.depsilon0_0=0.0;
    del_pv.depsilon1_0=del_pv.depsilon1_1=del_pv.depsilon1_2=0.0;
    
    // update all required SD related terms
    if(col<0)
    {
        // always reset all source vectors
        for(int i=0; i<pars.n_max+3; i++)
        {
            b_vec_p[i]=b_vec_v[i]=0.0;
            Q0_vec [i]=S0_vec [i]=0.0;
            Q1_vec [i]=0.0;
            
            for (int ell=0; ell<n_FH; ell++) { S1_vec[ell][i]=0.0; }

            C0[i]=0.0;
        }

        // SD vectors background and perturbed level
        Get_y0_0  (state, y00);
        Get_y1_ell(state, 0, y10);
        Get_y1_ell(state, 1, y11);
        Get_y1_ell(state, 2, y12);

        // photon energy densities with distortions
        if(pars.calc_corrs && pars.kinematic_corrs)
        {
            del_pv.epsilon0_0=Get_epsilon(y00);
            del_pv.epsilon1_0=Get_epsilon(y10);
            del_pv.epsilon1_1=Get_epsilon(y11);
            del_pv.epsilon1_2=Get_epsilon(y12);
        }
        
        // Kompaneets matrix terms + DC/BR em
        MT_y00 = M_dot_V(Thermalization_matrix , y00);
        MT_y10 = M_dot_V(Thermalization_matrix , y10);
        
        if(pars.perturbed_therm_sc)
            MBK_y00 = M_dot_V(BK_matrix, y00);

        if(pars.perturbed_therm_sc || pars.perturbed_therm_em)
            Memsc_y00=M_dot_V(KD_matrix, y00);

        if(pars.perturbed_therm_em && pars.correct_gauge_xc && bg.xc!=0.0)
            for(int row=0; row<pars.n_max+3; ++row)
                emission_temperature_y00[row]=emission_temperature_term(row, y00.data());
        
        // compute boosting terms
        if(pars.Potential_driving || pars.Doppler_driving)
        {
            MB_y00 = M_dot_V(Boost_matrix, y00); // == MB * y^(0)

            if(pars.Potential_driving) b_vec_p=MB_y00;
            if(pars.Doppler_driving  ) b_vec_v=MB_y00;
        }
        
        //----------------------------------------------------------------------
        // Heating term going into the Y component only
        //----------------------------------------------------------------------
        // Comment: '-' from convention of heater / source terms
        // Comment: convert heating from d/dz to d/deta
        // Comment: 1/4 for conversion to Y source
        //----------------------------------------------------------------------
        Q0_vec[1] = -dQ_dz/bg.deta_dz/4.0;

        if(pars.calc_corrs && pars.kinematic_corrs)
            epsilon_QS=Get_epsilon(Q0_vec);
        
        //source terms, return a vector in Yn basis
        for (int i=0; i<(int)dS_dz.size(); i++)
            S0_vec[i]+=-dS_dz[i]/bg.deta_dz;
        
        if(pars.calc_corrs && pars.kinematic_corrs)
            epsilon_QS+=Get_epsilon(S0_vec)/4.0;
        
        if(pars.perturbed_heating)
        {
            double delta_dm = state[index_delta_dm];
            double delta_b  = state[index_delta_b ];
            double theta0   = state[index_theta   ];
            double ddelta_b = - 3.0*pv.dphi - kv*state[index_v_b];

            // (a v_dm)'=a k Psi, so that the clock of the dark matter is ahead by a v_dm/k (here in sec)
            double dt_dm = state[index_v_dm]*bg.a/(kv*const_cl);

            Q1_vec[1] = -heater->eval_pert(bg, delta_dm, delta_b, pv.psi, dt_dm)/bg.deta_dz/4.0;
            
            dS1_dz=source->eval_pert(bg, theta0, delta_b, pv.psi, ddelta_b);
            for (int i=0; i<(int)dS1_dz.size(); i++)
                S1_vec[0][i]+=-dS1_dz[i]/bg.deta_dz;


            //-------------------------------------------------------------------------
            // Save the perturbed source term for higher multipoles.
            //-------------------------------------------------------------------------
            const auto add_source_multipole = [&](int ell, double temperature)
            {
                dS1_dz = source->eval_pert_ell(bg, temperature, ell);
                for (int i=0; i<(int)dS1_dz.size(); i++)
                    S1_vec[ell][i]+=-dS1_dz[i]/bg.deta_dz;
            };

           for(int ell=1; ell<n_FH_shared; ell++)
                add_source_multipole(ell, state[index_theta+ell]);

            //-------------------------------------------------------------------------
            // Intrinsic sources can contribute beyond the temperature hierarchy.
            //-------------------------------------------------------------------------
            for(int ell=n_FH_shared; ell<n_FH; ell++)
                add_source_multipole(ell, 0.0);

            // C0 term
            if(pars.perturbed_therm_sc)
            {
                C0[1]=-4.0*Q0_vec[1];
                if(pars.n_max>0) C0[2]=4.0*Q0_vec[1];
            }
        }

        // kinematic corrections
        if(pars.kinematic_corrs)
        {
            kin_MT_y00=M_dot_V(kinBoost_matrix, MT_y00);
            kin_Q0    =M_dot_V(kinBoost_matrix, Q0_vec);
            kin_S0    =M_dot_V(kinBoost_matrix, S0_vec);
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
    }

    // photon energy densities with distortions
    if(pars.calc_corrs && pars.kinematic_corrs)
    {
        if(col>=index_theta_bg && col<=index_mu_bg)
            del_pv.depsilon0_0=Get_FH_epsilon_S(col-index_theta_bg);
        
        if(col==index_theta+shift_corr+0) del_pv.depsilon1_0=Get_FH_epsilon_S(0);
        if(col==index_theta+shift_corr+1) del_pv.depsilon1_1=Get_FH_epsilon_S(0);
        if(col==index_theta+shift_corr+2) del_pv.depsilon1_2=Get_FH_epsilon_S(0);

        for (int iy{1}; iy<pars.n_max+3; ++iy)
        {
            int SD_index = index_y + (iy-1)*n_FH;
            
            if(col==SD_index+0) del_pv.depsilon1_0=Get_FH_epsilon_S(iy);
            if(col==SD_index+1) del_pv.depsilon1_1=Get_FH_epsilon_S(iy);
            if(col==SD_index+2) del_pv.depsilon1_2=Get_FH_epsilon_S(iy);
        }
    }
    
    //-------------------------------------------------------------------------
    // Pre-CT-009 Jacobian block (a3b6da7b). To restore the old behavior,
    // comment out the entire active block below and uncomment this one.
    // TODO: Check bug effect on power spectra
    //-------------------------------------------------------------------------
    /*
    // jacobian for perturbed sourcing term
    if(pars.perturbed_heating)
    {
        double dQ1_dz=0.0;

        int multipole_ell = 0; // set to the monopole by default, will be updated if source has higher multipole contributions
        for (int ell=1; ell<n_FH; ell++) // the source can give perturbations to higher multipoles
        {
            if(col==index_theta+ell)
            {
                dS1_dz = source->eval_pert_ell(bg, 1.0, ell, 1);
                multipole_ell = ell;
            }
        }
        if(col == index_theta)
        {
            dS1_dz = source->eval_pert(bg, 1.0, 0, pv.psi, -3.0*pv.ddphi, 1);
        }
        if(col==index_delta_dm)  //TO DO: is it okay without else here?
        {
            dQ1_dz = heater->eval_pert(bg, 1.0, 0, pv.dpsi);
        }
        else if(col==index_delta_b)
        {
            dQ1_dz = heater->eval_pert(bg, 0, 1.0, pv.dpsi);
            dS1_dz = source->eval_pert(bg, 0, 1.0, pv.dpsi, -3.0*pv.ddphi, 1);
        }
        else if (col==index_v_b)
        {
            dS1_dz = source->eval_pert(bg, 0, 0, pv.dpsi, -3.0*pv.ddphi-kv, 1);
        }
        else if(pv.dpsi!=0.0 || pv.ddphi!=0.0)
        {
            dQ1_dz = heater->eval_pert(bg, 0, 0, pv.dpsi);
            dS1_dz = source->eval_pert(bg, 0, 0, pv.dpsi, -3.0*pv.ddphi, 1);
        }

        // copy source into required vector
        dQ1_vec[1]=-dQ1_dz/bg.deta_dz/4.0;

        for (int i=0; i<(int)dS1_dz.size(); i++)
            dS1_vec[multipole_ell][i]+=-dS1_dz[i]/bg.deta_dz;
    }
    */

    //-------------------------------------------------------------------------
    // CT-009: Accumulate the higher-multipole source in dS1_vec[ell] as it
    // is evaluated, and write the monopole source to dS1_vec[0].
    // Use pv.dpsi and include both the direct theta derivative and the
    // metric contribution in the theta column.
    // Include the metric source for dark matter and the metric heating
    // for the theta and baryon-velocity columns.
    //-------------------------------------------------------------------------
    if(pars.perturbed_heating)
    {
        double dQ1_dz=0.0;

        for (int ell=1; ell<n_FH_shared; ell++)
        {
            if(col==index_theta+ell)
            {
                const auto dS1_ell_dz=source->eval_pert_ell(bg, 1.0, ell, 1);
                for (int i=0; i<(int)dS1_ell_dz.size(); i++)
                    dS1_vec[ell][i]+=-dS1_ell_dz[i]/bg.deta_dz;
            }
        }

        // The column checks give the direct derivatives as 0 or 1.
        const bool theta_column=col==index_theta;
        const bool dark_matter_column=col==index_delta_dm;
        const bool dark_matter_velocity_column=col==index_v_dm;
        const bool baryon_density_column=col==index_delta_b;
        const bool baryon_velocity_column=col==index_v_b;
        
        if(theta_column || dark_matter_column || dark_matter_velocity_column || baryon_density_column ||
           baryon_velocity_column || pv.dpsi!=0.0 || pv.ddphi!=0.0)
        {
            const double baryon_rate_derivative=-3.0*pv.ddphi-(baryon_velocity_column ? kv : 0.0);
            dQ1_dz = heater->eval_pert(bg, dark_matter_column, baryon_density_column, pv.dpsi,
                                       dark_matter_velocity_column ? bg.a/(kv*const_cl) : 0.0);
            dS1_dz = source->eval_pert(bg, theta_column, baryon_density_column,
                                       pv.dpsi, baryon_rate_derivative, 1);
        }

        // copy source into required vector
        dQ1_vec[1]=-dQ1_dz/bg.deta_dz/4.0;

        for (int i=0; i<(int)dS1_dz.size(); i++)
            dS1_vec[0][i]+=-dS1_dz[i]/bg.deta_dz;
    }
}

//============================================================================//
// general function for adding potential terms
//============================================================================//
void yn_T_aniso_system::add_potential_terms_SD(double val, int ell,
                                               const vector<double> &b,
                                               double *f)
{
    // theta_corr terms
    if(pars.calc_corrs) f[index_theta+shift_corr+ell] += b[0]*val;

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
void yn_T_aniso_system::add_Psi_terms(double Psi, double *f)
{
    f[index_v_dm      ] += kv*Psi;
    f[index_v_b       ] += kv*Psi;
    f[index_neutrino+1] += kv/3.0*Psi;
    f[index_theta   +1] += kv/3.0*Psi;
}
    
//============================================================================//
// Phi_dot terms
//============================================================================//
void yn_T_aniso_system::add_Phidot_terms(double Phidot, double *f)
{
    f[index_delta_dm  ] += -3.0*Phidot;
    f[index_delta_b   ] += -3.0*Phidot;
    f[index_neutrino+0] += -Phidot;
    f[index_theta   +0] += -Phidot;
}

//============================================================================//
// main ODE setup
//============================================================================//
void yn_T_aniso_system::def_ODE_standard(int neq, double z,
                                         const pert_vars &p,
                                         double* state, double *f)
{
    double vt_dm   = state[index_v_dm   ];
    double delta_b = state[index_delta_b];
    double vt_b    = state[index_v_b    ];

    //===========================================================================
    // standard equation part
    //===========================================================================
    // all terms related to Psi
    add_Psi_terms(p.psi, f);
    
    // Phi equation
    f[index_phi] += p.dphi;

    // DM equations
    f[index_delta_dm] += -kv*vt_dm;
    f[index_v_dm    ] += -bg.Hc*vt_dm;

    // baryon equations
    f[index_delta_b] += -kv*vt_b;
    f[index_v_b    ] += -bg.Hc*vt_b+kv*bg.sig_s2*delta_b;

    // add all terms from Phi
    add_Phidot_terms(f[index_phi], f);
    
    // all Liouville terms for nu and photons
    add_Liouville_terms(kv, bg.eta, state, f, index_neutrino, n_neutrino);
    add_Liouville_terms(kv, bg.eta, state, f, index_theta   , n_theta   );
    add_Liouville_terms(kv, bg.eta, state, f, index_theta_P , n_theta   );

    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_terms(bg, state, f, pars.include_pol, index_v_b, index_theta, index_theta_P, n_theta);

    return;
}

//============================================================================//
void yn_T_aniso_system::def_ODE_full(int neq, double z, double* state, double *f)
{
    double delta_b = state[index_delta_b];
    double vt_b    = state[index_v_b    ];
    double theta0  = state[index_theta  ];
    double theta1  = state[index_theta+1];


    //===========================================================================
    // standard variables
    //===========================================================================
    def_ODE_standard(neq, z, pv, state, f);

    //===========================================================================
    // corrections to standard variables
    //===========================================================================

    //---------------------------------------------------------------------------
    // all SD terms related to potentials [no correction from del_phi / del_psi!]
    //---------------------------------------------------------------------------
    add_potential_terms_SD(-f[index_phi], 0, b_vec_p, f);
    add_potential_terms_SD(kv/3.0*pv.psi, 1, b_vec_p, f);

    if(pars.calc_corrs)
    {
        def_ODE_standard(neq, z, del_pv, &state[shift_corr], &f[shift_corr]);

        // additional kinematic corrections to v_b equation
        if(pars.kinematic_corrs)
        {
            // Overwrite the standard velocity RHS for numerical stability (CT013).
            // Combine opposing G-dipole drag terms before evaluation; adding and then
            // subtracting the standard drag can lose small terms to roundoff and hide
            // tiny velocity corrections from the numerical Jacobian.
            f[index_v_b+shift_corr] = kv*del_pv.psi
                -bg.Hc*state[index_v_b+shift_corr]
                +kv*bg.sig_s2*state[index_delta_b+shift_corr]
                +bg.dtau_deta/bg.R*(3.0*del_pv.epsilon1_1/4.0-vt_b*del_pv.epsilon0_0-state[index_v_b+shift_corr]);

            f[index_v_b+shift_corr] +=-3.0/bg.R*vt_b*epsilon_QS;
            f[index_v_b+shift_corr] +=-3.0/bg.R*bg.dtau_deta*4.0*theta_bar*(theta1-vt_b/3.0);
        }
    }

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
    for (int i{0}; i<(int)Q0_vec.size(); i++)
        f[index_theta_bg+i] += Q0_vec[i] + S0_vec[i];

    //---------------------------------------------------------------------------
    // inhomogeneous part [comment: this neglects and correction to theta]
    //---------------------------------------------------------------------------

    //---------------------------------------------------------------------------
    // yn and mu monopole terms
    //---------------------------------------------------------------------------
    for (int iy{0}; iy<pars.n_max+3; ++iy)
    {
        int SD_index = (iy==0 ? index_theta+shift_corr : index_y + (iy-1)*n_FH);

        // normal propagation and Thomson terms [do not duplicate those for temperature]
        if(iy>0)
        {
            add_Liouville_terms (kv, bg.eta  , state, f, SD_index, n_FH);
            add_Thomson_terms_SD(bg.dtau_deta, state, f, SD_index, n_FH);
        }

        // Doppler driving term
        f[SD_index+1] += bg.dtau_deta*b_vec_v[iy]*vt_b/3.0;

        // Thermalization terms for distortion monopoles
        f[SD_index+0] += bg.dysc_deta*MT_y10[iy];

        // additional kinematic corrections
        if(pars.kinematic_corrs)
        {
            // kinematic corrections from scattering
            f[SD_index+1] +=-bg.dysc_deta*kin_MT_y00[iy]*vt_b/3.0;
            // kinematic corrections from sources
            f[SD_index+1] +=-(kin_Q0[iy]+kin_S0[iy])*vt_b/3.0;
        }

        // distortion terms from perturbed emission & scattering
        if(pars.perturbed_therm_sc || pars.perturbed_therm_em)
            f[SD_index+0] += bg.dysc_deta * (delta_b+theta0+pv.psi) * Memsc_y00[iy];

        if(pars.perturbed_therm_em && pars.correct_gauge_xc && bg.xc!=0.0)
            f[SD_index+0] += bg.dysc_deta * (theta0*emission_temperature_y00[iy]
                                             + delta_b*emission_ion_term(iy, y00.back()));
        
        if(pars.perturbed_therm_sc)
        {
            f[SD_index+0] += bg.dysc_deta * theta0 * MBK_y00[iy];
            
            if(pars.perturbed_heating) f[SD_index+0] += theta0 * C0[iy];
        }
    }

    //---------------------------------------------------------------------------
    // perturbed heating term (if set)
    //---------------------------------------------------------------------------
    // Apply heating/sourcing only to perturbation equations, not background
    // Q1_vec[0] -> theta perturbations (added below if activated)
    // Q1_vec[1...n_max+1] -> y_n monopole perturbations
    // Q1_vec.back() -> mu perturbations
    //---------------------------------------------------------------------------
    for (int i{0}; i<(int)Q1_vec.size()-2; ++i)  // exclude theta and mu
        f[index_y + i*n_FH] += Q1_vec[i+1];      // Add to monopole of each y_n

    f[index_theta+shift_corr] += Q1_vec[0];      // Add theta correction
    f[index_mu]               += Q1_vec.back();  // Add to mu monopole

    for (int ell{0}; ell<n_FH_shared; ell++)
        f[index_theta+shift_corr+ell] += S1_vec[ell][0];     // Add theta multipoles

    for (int ell{0}; ell<n_FH; ell++)
    {
        for (int i{0}; i<(int)S1_vec[0].size()-2; ++i)       // exclude theta and mu
            f[index_y + i*n_FH + ell] += S1_vec[ell][i+1];   // Add to each y_n_ell for the source

        f[index_mu              +ell] += S1_vec[ell].back(); // Add to mu multipole
    }
    
    // do not evolve delta vars at all
    if(!pars.calc_corrs)
        for(int i=index_phi+shift_corr; i<index_y; ++i) f[i]=0.0;
            
    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void yn_T_aniso_system::def_ODE_standard_jac(int neq, double z,
                                             const pert_vars &p,
                                             double* state, double *f, int col)
{
    //===========================================================================
    // standard equation part
    //===========================================================================
    // all terms related to Psi
    if(p.ddphi!=0.0) f[index_phi] += p.ddphi;
    if(p.dpsi !=0.0) add_Psi_terms(p.dpsi, f);
    
    if(col==index_v_dm)
    {
        f[index_delta_dm] +=-kv;
        f[index_v_dm    ] +=-bg.Hc;
    }
    else if(col==index_delta_b)
    {
        f[index_v_b] +=kv*bg.sig_s2;
    }
    else if(col==index_v_b)
    {
        f[index_delta_b] +=-kv;
        f[index_v_b    ] +=-bg.Hc;
    }

    // add all terms from Phi
    add_Phidot_terms(f[index_phi], f);
    
    // all Liouville terms for nu and photons
    add_Liouville_jac_terms(kv, bg.eta, f, index_neutrino, n_neutrino, col);
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta   , n_theta   , col);
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta_P , n_theta   , col);

    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_jac_terms(bg, f, pars.include_pol, index_v_b, index_theta, index_theta_P, n_theta, col);

    return;
}

//============================================================================//
void yn_T_aniso_system::def_ODE_jac(int neq, double z, double* state, double *f, int col)
{
    if(!pars.calc_corrs)
        if(index_phi+shift_corr<=col && col<index_y) return;
        
    double delta_b = state[index_delta_b];
    double vt_b    = state[index_v_b    ];
    double theta0  = state[index_theta  ];
    
    //===========================================================================
    // standard variables
    //===========================================================================
    def_ODE_standard_jac(neq, z, pv, state, f, col);
    
    //===========================================================================
    // corrections to standard variables
    //===========================================================================
    def_ODE_standard_jac(neq, z, del_pv, &state[shift_corr], &f[shift_corr], col-shift_corr);
    
    //===========================================================================
    // distortion effects on the corrections to the standard equations
    //===========================================================================
    if(f[index_phi]!=0) add_potential_terms_SD(-f[index_phi] , 0, b_vec_p, f);
    if(pv.dpsi     !=0) add_potential_terms_SD(kv/3.0*pv.dpsi, 1, b_vec_p, f);

    if(col>=index_theta_bg && col<=index_mu_bg)
    {
        //-----------------------------------------------------------------------
        // all terms related to potentials
        //-----------------------------------------------------------------------
        add_potential_terms_SD(     -pv.dphi, 0, db_vec_p, f);
        add_potential_terms_SD(kv/3.0*pv.psi, 1, db_vec_p, f);

        // additional kinematic corrections
        if(pars.kinematic_corrs)
        {
            // we have to remove theta1_corr because it was added in Thomson part
            double dum=-vt_b/3.0*del_pv.depsilon0_0;
            f[index_v_b+shift_corr] += 3.0/bg.R*bg.dtau_deta*dum;
        }
    }
    
    // additional kinematic corrections
    if(pars.kinematic_corrs)
    {
        if(col==index_v_b)
        {
          // we have to remove theta1_corr because it was added in Thomson part
            double dum=-1.0/3.0*del_pv.epsilon0_0;
            f[index_v_b+shift_corr] += 3.0/bg.R*bg.dtau_deta*dum;
            f[index_v_b+shift_corr] +=-3.0/bg.R*epsilon_QS;
            f[index_v_b+shift_corr] +=-3.0/bg.R*bg.dtau_deta*4.0*theta_bar*(-1.0/3.0);
        }
        else if(col==index_theta+1)
        {
            f[index_v_b+shift_corr] +=-3.0/bg.R*bg.dtau_deta*4.0*theta_bar;
        }
        else if(col==index_theta+shift_corr+1)
        {
            double dum=-1.0;
            f[index_v_b+shift_corr] += 3.0/bg.R*bg.dtau_deta*dum;
        }
        
        // these can simply always be added even if ==0
        double dum=del_pv.depsilon1_1/4.0;
        f[index_v_b+shift_corr] += 3.0/bg.R*bg.dtau_deta*dum;
    }

    //===========================================================================
    // SD specific equations
    //===========================================================================
    // Homogeneous derivatives
    //---------------------------------------------------------------------------
    if(col>=index_theta_bg && col<=index_mu_bg)
    {
        //-----------------------------------------------------------------------
        // monopole term for each y_i
        //-----------------------------------------------------------------------
        int iy00 = col-index_theta_bg;
        
        //-----------------------------------------------------------------------
        // homogeneous equations
        //-----------------------------------------------------------------------
        for(int i{0}; i<pars.n_max+3; ++i)
            f[index_theta_bg+i] += bg.dysc_deta*Thermalization_matrix[i][iy00];

        //-----------------------------------------------------------------------
        // for kinematic corrections from scattering with homogeneous part
        //-----------------------------------------------------------------------
        vector<double> dkin_MT_y00(pars.n_max+3);
        
        // copy vector MT dy00/dyi
        for(int i{0}; i<pars.n_max+3; ++i)
            dkin_MT_y00[i]= Thermalization_matrix[i][iy00];
        
        // compute 1-MB term
        dkin_MT_y00=M_dot_V(kinBoost_matrix, dkin_MT_y00);
        
        //-----------------------------------------------------------------------
        // inhomogeneous equations
        //-----------------------------------------------------------------------
        for (int iy10{0}; iy10<pars.n_max+3; ++iy10)
        {
            int SD_index = (iy10==0 ? index_theta+shift_corr : index_y + (iy10-1)*n_FH);

            //-------------------------------------------------------------------
            // Doppler driving term
            //-------------------------------------------------------------------
            f[SD_index+1] += bg.dtau_deta*db_vec_v[iy10]*vt_b/3.0;

            //-------------------------------------------------------------------
            // kinematic corrections from scattering with homogeneous part
            //-------------------------------------------------------------------
            if(pars.kinematic_corrs)
                f[SD_index+1] +=-bg.dysc_deta*dkin_MT_y00[iy10]*vt_b/3.0;

            //-------------------------------------------------------------------
            // distortion terms from perturbed emission & scattering
            //-------------------------------------------------------------------
            if(pars.perturbed_therm_sc || pars.perturbed_therm_em)
                f[SD_index+0] += bg.dysc_deta * (delta_b+theta0+pv.psi) * KD_matrix[iy10][iy00];

            if(pars.perturbed_therm_sc)
                f[SD_index+0] += bg.dysc_deta * theta0 * BK_matrix [iy10][iy00];

            if(pars.perturbed_therm_em && pars.correct_gauge_xc && bg.xc!=0.0)
            {
                double response=theta0*bg.xc*emission_commutator[iy10][iy00];
                if(col==index_mu_bg)
                    response+=theta0*xc_response.temperature*emission_rate_coefficient(iy10)
                              + delta_b*emission_ion_term(iy10, 1.0);
                f[SD_index+0] += bg.dysc_deta*response;
            }
        }
    }
    //---------------------------------------------------------------------------
    // inhomogeneous derivatives with respect to standard variable
    //---------------------------------------------------------------------------
    for (int iy10{0}; iy10<pars.n_max+3; ++iy10)
    {
        int SD_index = (iy10==0 ? index_theta+shift_corr : index_y + (iy10-1)*n_FH);

        // kinematic corrections
        if(col==index_v_b)
        {
            // Doppler driving term
            f[SD_index+1] += bg.dtau_deta*b_vec_v[iy10]/3.0;

            if(pars.kinematic_corrs)
            {
                // kinematic corrections from scattering
                f[SD_index+1] +=-bg.dysc_deta*kin_MT_y00[iy10]/3.0;
                // kinematic corrections from sources
                f[SD_index+1] +=-(kin_Q0[iy10]+kin_S0[iy10])/3.0;
            }
        }
        
        // distortion terms from perturbed emission & scattering
        if(pars.perturbed_therm_sc || pars.perturbed_therm_em)
        {
            if(col==index_theta || col==index_delta_b)
                f[SD_index+0] += bg.dysc_deta * Memsc_y00[iy10];

            if(pv.dpsi!=0.0)
                f[SD_index+0] += bg.dysc_deta * pv.dpsi * Memsc_y00[iy10];
        }

        if(pars.perturbed_therm_em && pars.correct_gauge_xc && bg.xc!=0.0)
        {
            if(col==index_theta)
                f[SD_index+0] += bg.dysc_deta*emission_temperature_term(iy10, state+index_theta_bg);
            else if(col==index_delta_b)
                f[SD_index+0] += bg.dysc_deta*emission_ion_term(iy10, state[index_mu_bg]);
        }
        
        if(pars.perturbed_therm_sc)
        {
            if(col==index_theta)
            {
                f[SD_index+0] += bg.dysc_deta * MBK_y00[iy10];

                if(pars.perturbed_heating) f[SD_index+0] += C0[iy10];
            }
        }
    }

    //---------------------------------------------------------------------------
    // inhomogeneous derivatives for distortion variables
    //---------------------------------------------------------------------------
    for (int iy10{0}; iy10<pars.n_max+3; ++iy10)
    {
        int SD_index = (iy10==0 ? index_theta+shift_corr : index_y + (iy10-1)*n_FH);

        // normal propagation and Thomson terms [comment: col is checked internally]
        if(iy10>0)
        {
            add_Liouville_jac_terms(kv, bg.eta, f, SD_index, n_FH, col);
            add_Thomson_jac_terms_SD(bg.dtau_deta, state, f, SD_index, n_FH, col);
        }

        // check which yn1 does col correspond to
        for(int j=0; j<pars.n_max+2; j++) // Comment: no term for theta [JC]
        {
            int iyn1=j+1;
            int ell=col-(index_y + j*n_FH);
            // only if ell == 0 --> do derivative else not
            if(ell==0) f[SD_index+0] += bg.dysc_deta*Thermalization_matrix[iy10][iyn1];
        }
    }

    //---------------------------------------------------------------------------
    // perturbed heating term (if set)
    //---------------------------------------------------------------------------
    if(pars.perturbed_heating)
    {
        for (int i{0}; i<(int)dQ1_vec.size()-2; ++i)  // exclude theta and mu
            f[index_y + i*n_FH] += dQ1_vec[i+1];      // Add to monopole of each y_n

        f[index_theta+shift_corr] += dQ1_vec[0];      // Add theta correction
        f[index_mu]               += dQ1_vec.back();  // Add to mu monopole

        for (int ell{0}; ell<n_FH_shared; ell++)
            f[index_theta+shift_corr+ell] += dS1_vec[ell][0];     // Add theta multipoles

        for (int ell{0}; ell<n_FH; ell++)
        {
            for (int i{0}; i<(int)dS1_vec[0].size()-2; ++i)       // exclude theta and mu
                f[index_y + i*n_FH + ell] += dS1_vec[ell][i+1];   // Add to each y_n_ell for the source

            f[index_mu              +ell] += dS1_vec[ell].back(); // Add to mu multipole
        }
    }
    
    // do not evolve delta vars at all
    if(!pars.calc_corrs)
        for(int i=index_phi+shift_corr; i<index_y; ++i) f[i]=0.0;

    return;
}

//============================================================================//
void yn_T_aniso_system::def_ODE(int neq, double z, double* state, double *f, int col)
{
    background_update(z);
    algebraic_update(z, state, col);
    SD_vector_update(z, state, col);
    algebraic_update_pert(z, state, col);

    for (int i{0}; i<neq; ++i) f[i] = 0.0;

    if (col < 0 || num_jac == 1) def_ODE_full(neq, z, state, f);
    else def_ODE_jac(neq, z, state, f, col);

    for (int i{0}; i<neq; ++i) f[i] *= bg.deta_dz;
}

//============================================================================//
// sources for LOS
//============================================================================//
double yn_T_aniso_system::Get_psi_prime(int shift, const pert_vars &p)
{
    // psi derivative [standard terms]
    double del_rho_r2_prime = bg.rho_g *_state.dy[index_theta   +2+shift]
                             +bg.rho_Nu*_state.dy[index_neutrino+2+shift];
    
    // psi derivative from distortion terms
    if(shift>0)
    {
        // check if variable was actually used
        double eps=p.epsilon1_2/4.0-4.0*theta_bar*_state.y[index_theta+2];
        
        if(fabs(eps)<1.0e-15)
        {
            // Match update_psi's discarded photon shear, retaining neutrinos.
            if(pars.kinematic_corrs)
                del_rho_r2_prime=bg.rho_Nu*_state.dy[index_neutrino+2+shift];
        }
        else
        {
            double depsilon1_2_dz=0.0;
            for(int iy=0; iy<(int)y12.size()-1; iy++) // exclude theta term which was added above
                depsilon1_2_dz+=Get_FH_epsilon_S(iy+1)*_state.dy[index_y + iy*n_FH+2];
            
            del_rho_r2_prime+=bg.rho_g*(depsilon1_2_dz/4.0-4.0*theta_bar*_state.dy[index_theta+2]);
        }
    }
     
    del_rho_r2_prime/=bg.deta_dz;
        
    // psi derivative
    return -8.0*bg.kappa/kv/kv*(-2.0*p.del_rho_r2*bg.Hc + del_rho_r2_prime) - p.dphi;
}

//============================================================================//
void yn_T_aniso_system::j_source_update_T(int shift,
                                          const pert_vars &p,
                                          double &j00_T,
                                          double &j10_T,
                                          double &j20_T)
{
    double theta_0  = _state.y[index_theta+0+shift];
    double v_b      = _state.y[index_v_b    +shift];

    double psi_prime=Get_psi_prime(shift, p);
    
    //---------------------------------------------------------------------------------------
    // standard terms temperature terms
    //---------------------------------------------------------------------------------------
    j00_T = theta_0;
    j00_T += p.psi + (psi_prime - p.dphi)/bg.dtau_deta;
    j10_T = v_b;
    j20_T = (_state.y[index_theta  +2+shift]
            +_state.y[index_theta_P  +shift]
            +_state.y[index_theta_P+2+shift])/2.0;
    
    return;
}

//============================================================================//
void yn_T_aniso_system::j_source_update_full()
{
    if (j_update_z == _state.z) return;
    
    j_update_z = _state.z;

    bool include_Thz_terms   =1;
    bool include_source_terms=1;
    bool include_b_0_terms   =1;

    double delta_b  = _state.y[index_delta_b];
    double theta_0  = _state.y[index_theta+0];
    double v_b      = _state.y[index_v_b    ];
    
    pv.dphi     = _state.dy[index_phi           ]/bg.deta_dz;
    del_pv.dphi = _state.dy[index_phi+shift_corr]/bg.deta_dz;
    double psi_prime=Get_psi_prime(0, pv);

    //---------------------------------------------------------------------------------------
    // prepare new terms from partial_eta b_0
    //---------------------------------------------------------------------------------------
    vector<double> MBMT_y00, MB_Q0, MB_S0;

    if(include_b_0_terms)
    {
        MBMT_y00=M_dot_V(Boost_matrix, MT_y00);
        MB_Q0   =M_dot_V(Boost_matrix, Q0_vec);
        MB_S0   =M_dot_V(Boost_matrix, S0_vec);
    }

    //---------------------------------------------------------------------------------------
    // standard temperature terms
    //---------------------------------------------------------------------------------------
    j_source_update_T(0, pv, j00_source_T, j10_source_T, j20_source_T);
    
    //---------------------------------------------------------------------------------------
    // all source distortion vectors for are being set here. No need to reset them
    //---------------------------------------------------------------------------------------
    for (int n{0}; n<pars.n_max+3; ++n)
    {
        // reset everything
        j00_source_y[n]=j10_source_y[n]=j20_source_y[n]=0.0;
        
        //---------------------------------------------------------------------------------------
        // corrections to standard temperature terms
        //---------------------------------------------------------------------------------------
        if(n==0)
            j_source_update_T(shift_corr, del_pv, j00_source_y[0], j10_source_y[0], j20_source_y[0]);
        
        //---------------------------------------------------------------------------------------
        // standard terms but with generalized potential driving
        //---------------------------------------------------------------------------------------
        if(n>0) j00_source_y[n] += y10[n]; // bug fix by Wayne Hu [TODO: check how it affects DP]
        j00_source_y[n] += (pv.psi + (psi_prime - pv.dphi)/bg.dtau_deta)*b_vec_p[n];

        //---------------------------------------------------------------------------------------
        // dipole term
        //---------------------------------------------------------------------------------------
        j10_source_y[n] += b_vec_v[n] * v_b;

        //---------------------------------------------------------------------------------------
        // quadrupole term
        //---------------------------------------------------------------------------------------
        if(n>0) j20_source_y[n] += y12[n]/2.0;

        //---------------------------------------------------------------------------------------
        // new terms from scattering [COMMENT: usually small around last scattering]
        //---------------------------------------------------------------------------------------
        if(include_Thz_terms)
        {
            // scattering of present distortion
            j00_source_y[n] += bg.theta_cmb * MT_y10[n];

            if(pars.perturbed_therm_sc || pars.perturbed_therm_em)
                j00_source_y[n] += bg.theta_cmb * (delta_b+pv.psi+theta_0) * Memsc_y00[n];

            if(pars.perturbed_therm_em && pars.correct_gauge_xc && bg.xc!=0.0)
                j00_source_y[n] += bg.theta_cmb * (theta_0*emission_temperature_y00[n]
                                                   + delta_b*emission_ion_term(n, y00.back()));

            if(pars.perturbed_therm_sc)
                j00_source_y[n] += bg.theta_cmb * theta_0 * MBK_y00[n];

            // kinematic corrections from scattering
            if(pars.kinematic_corrs)
                j10_source_y[n] +=-bg.theta_cmb * v_b * kin_MT_y00[n];
            
            // new terms from partial_eta b_0
            if(include_b_0_terms)
                j00_source_y[n] += bg.theta_cmb * pv.psi * MBMT_y00[n];
        }
        
        //---------------------------------------------------------------------------------------
        // explicit source terms
        //---------------------------------------------------------------------------------------
        if(include_source_terms)
        {
            // perturbed heating / sourcing
            if(pars.perturbed_heating)
            {
                j00_source_y[n] += (Q1_vec[n] + S1_vec[0][n])/bg.dtau_deta;
                
                if(pars.perturbed_therm_sc)  // bug fixed: 1/bg.dtau_deta was missing [JC, 18/05/26]
                    j00_source_y[n] += theta_0 * C0[n]/bg.dtau_deta;
                
                // only including direct sources up to quadrupole
                j10_source_y[n] += 3.0*S1_vec[1][n]/bg.dtau_deta;
                j20_source_y[n] += 5.0*S1_vec[2][n]/bg.dtau_deta;
            }
            
            // kinematic corrections from sources
            if(pars.kinematic_corrs)
                j10_source_y[n] +=-(kin_Q0[n]+kin_S0[n])*v_b/bg.dtau_deta;

            // new terms from partial_eta b_0
            if(include_b_0_terms)
                j00_source_y[n] += (MB_Q0[n]+MB_S0[n])*pv.psi/bg.dtau_deta;
        }
    }

    // add visibility factors for temperature terms
    j00_source_T*=bg.g_visi; j10_source_T*=bg.g_visi; j20_source_T*=bg.g_visi;

    // E sources are computed directly below. [comment: had to make sure not to drop the theta terms]
    j00_source_r = r_converter_obs.convert_w_theta(j00_source_y);
    j10_source_r = r_converter_obs.convert_w_theta(j10_source_y);
    j20_source_r = r_converter_obs.convert_w_theta(j20_source_y);
    
    // multiply by visiblity [comment: r-basis vector usually has a different size that the computation basis vector...]
    for (int n{0}; n<(int)j00_source_r.size(); ++n)
    { j00_source_r[n]*=bg.g_visi; j10_source_r[n]*=bg.g_visi; j20_source_r[n]*=bg.g_visi; }
    
    // reset whatever is in the theta terms if the corrections are not requested
    if(!pars.calc_corrs){ j00_source_r[0]=j10_source_r[0]=j20_source_r[0]=0.0; return; }
}

//============================================================================//
void yn_T_aniso_system::j_source_update_approx()
{
    if (j_update_z == _state.z) return;

    j_update_z = _state.z;

    pv.dphi = _state.dy[index_phi]/bg.deta_dz;
    double psi_prime=Get_psi_prime(0, pv);

    //---------------------------------------------------------------------------------------
    // standard temperature terms
    //---------------------------------------------------------------------------------------
    j_source_update_T(0, pv, j00_source_T, j10_source_T, j20_source_T);

    //---------------------------------------------------------------------------------------
    // all source distortion vectors for are being set here. No need to reset them
    //---------------------------------------------------------------------------------------
    for (int n{0}; n<pars.n_max+3; ++n)
    {
        // reset everything
        j00_source_y[n]=j10_source_y[n]=j20_source_y[n]=0.0;

        //---------------------------------------------------------------------------------------
        // corrections to standard temperature terms
        //---------------------------------------------------------------------------------------
        if(n==0)
            j_source_update_T(shift_corr, del_pv, j00_source_y[0], j10_source_y[0], j20_source_y[0]);

        //---------------------------------------------------------------------------------------
        // standard terms but with generalized potential driving
        //---------------------------------------------------------------------------------------
        if(n>0) j00_source_y[n] += _state.y[index_theta+0]*MB_y00[n];
        j00_source_y[n] += (pv.psi + (psi_prime - pv.dphi)/bg.dtau_deta)*b_vec_p[n];

        //---------------------------------------------------------------------------------------
        // standard terms but with generalized Doppler driving
        //---------------------------------------------------------------------------------------
        j10_source_y[n] += b_vec_v[n] * _state.y[index_v_b];

        //---------------------------------------------------------------------------------------
        // quadrupole term
        //---------------------------------------------------------------------------------------
        //if(n>0) j20_source_y[n] += _state.y[index_theta+2]*MB_y00[n]/2.0;
        if(n>0) j20_source_y[n] += (_state.y[index_theta+2]+_state.y[index_theta_P]+_state.y[index_theta_P+2])*MB_y00[n]/2.0;
    }

    // add visibility factors for temperature terms
    j00_source_T*=bg.g_visi; j10_source_T*=bg.g_visi; j20_source_T*=bg.g_visi;

    // E sources are computed directly below. [comment: had to make sure not to drop the theta terms]
    j00_source_r = r_converter_obs.convert_w_theta(j00_source_y);
    j10_source_r = r_converter_obs.convert_w_theta(j10_source_y);
    j20_source_r = r_converter_obs.convert_w_theta(j20_source_y);

    // multiply by visiblity [comment: r-basis vector usually has a different size that the computation basis vector...]
    for (int n{0}; n<(int)j00_source_r.size(); ++n)
    { j00_source_r[n]*=bg.g_visi; j10_source_r[n]*=bg.g_visi; j20_source_r[n]*=bg.g_visi; }

    // reset whatever is in the theta terms if the corrections are not requested
    if(!pars.calc_corrs){ j00_source_r[0]=j10_source_r[0]=j20_source_r[0]=0.0; return; }
}

//============================================================================//
void yn_T_aniso_system::j_source_update()
{
    if (pars.PS_tight_coupling) j_source_update_approx();
    else j_source_update_full();
}

//============================================================================//
double yn_T_aniso_system::get_j_00_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    algebraic_update_pert(_state.z, &_state.y[0], -1);
    j_source_update();

    if(r_converter_obs.Get_rmax()!=6)
        throw_error("yn_T_aniso_system::get_j_00_source", "check converter", 40);
    
    if (req == T ) return j00_source_T+j00_source_r[0];
    if (req == T_corr) return j00_source_r[0];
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
double yn_T_aniso_system::get_j_10_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    algebraic_update_pert(_state.z, &_state.y[0], -1);
    j_source_update();

    if(r_converter_obs.Get_rmax()!=6)
        throw_error("yn_T_aniso_system::get_j_10_source", "check converter", 40);
    
    if (req == T ) return j10_source_T+j10_source_r[0];
    if (req == T_corr) return j10_source_r[0];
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
double yn_T_aniso_system::get_j_20_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    algebraic_update_pert(_state.z, &_state.y[0], -1);
    j_source_update();

    if(r_converter_obs.Get_rmax()!=6)
        throw_error("yn_T_aniso_system::get_j_20_source", "check converter", 40);
    
    if (req == T ) return j20_source_T+j20_source_r[0];
    if (req == T_corr) return j20_source_r[0];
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
double yn_T_aniso_system::get_j_22_source(PS_request req)
{
    if (req == E)
    {
        double Eterms=_state.y[index_theta  +2]
                     +_state.y[index_theta_P+0]
                     +_state.y[index_theta_P+2];
        
        // corrections
        if(pars.calc_corrs)
            Eterms+=_state.y[index_theta  +2+shift_corr]
                   +_state.y[index_theta_P+0+shift_corr]
                   +_state.y[index_theta_P+2+shift_corr];
        
        return bg.g_visi*sqrt(6.0)*Eterms/2.0;
    }

    return 0.0;
}

//============================================================================//
// setup some return of redshift info from solver
//============================================================================//
// ths function is just for testing and printing some info about functions
// which would not printed otherwise.
//=============================================================================//
vector<string> yn_T_aniso_system::get_redshift_info_header()
{
    vector<string> dum;
    
    dum.push_back("z");
    dum.push_back("Tcmb");
    // dum.push_back("H");
    // dum.push_back("xi_e");
    // dum.push_back("lambda_0");
    // dum.push_back("gamma_con_0");
    // dum.push_back("dlngamma_con_0_dlnz-no_Xe");
    // dum.push_back("dlngamma_con_0_dlnz");
    // dum.push_back("dlngamma_con_0_dlnz-T");
    // dum.push_back("dlngamma_con_0_dlnz-H");
    dum.push_back("psi");
    dum.push_back("del_psi");
/*
    // output special solutions
    dum.push_back("delta_Theta_0_approx");
    dum.push_back("delta_Theta_1_approx");
    dum.push_back("delta_Theta_2_approx");
    dum.push_back("y_0_approx");
    dum.push_back("y_1_approx");
    dum.push_back("y_2_approx");
    dum.push_back("mu_0_approx");
    dum.push_back("mu_1_approx");
    dum.push_back("mu_2_approx");
*/
    dum.push_back("a=1/(1+z)");

    return dum;
}

vector<double> yn_T_aniso_system::get_redshift_info()
{
    vector<double> dum;
    
    dum.push_back(bg.zv);
    dum.push_back(cosm->TCMB(bg.zv));
    // dum.push_back(cosm->H(bg.zv));
    // dum.push_back(cosm->xi_e(bg.zv));
    // dum.push_back(cosm->lambda_0(bg.zv));
    // dum.push_back(cosm->gamma_con_0(bg.zv, 1e-8, 1e-8)); // just some example values...
    // bando ba
    dum.push_back(pv.psi);
    dum.push_back(del_pv.psi);
/*
    // output approximate solutions
    vector<double> b_00=r_converter_sc.convert_w_theta(MB_y00);

    dum.push_back(b_00[0]     * _state.y[index_theta+0]); // delta_Theta_0_approx
    dum.push_back(b_00[0]     * _state.y[index_theta+1]); // delta_Theta_1_approx
    dum.push_back(b_00[0]     * _state.y[index_theta+2]); // delta_Theta_2_approx
    dum.push_back(b_00[1]     * _state.y[index_theta+0]); // y^(1)_0_approx 
    dum.push_back(b_00[1]     * _state.y[index_theta+1]); // y^(1)_1_approx 
    dum.push_back(b_00[1]     * _state.y[index_theta+2]); // y^(1)_2_approx 
    dum.push_back(b_00.back() * _state.y[index_theta+0]); // mu_0_approx
    dum.push_back(b_00.back() * _state.y[index_theta+1]); // mu_1_approx
    dum.push_back(b_00.back() * _state.y[index_theta+2]); // mu_2_approx
*/
    dum.push_back(1.0/(1.0+bg.zv));

    return dum;
}

// Function to change the basis of the D(x) coefficients and output them to a file for testing purposes
void yn_T_aniso_system::change_basis_D( const basis_request &basis)
{
    string Jbb_filename=(string)THERMALIZEPATH+"./frequency_hierarchy_module/Photon-conversion-data/Dp_conv_coefs.dat";
    vector<vector<double>> data = load_data_from_file(Jbb_filename, 18, 0); // File has 18 columns

    rdistortion_converter converter(basis);

    vector<double> nmax = {0,1,3,5,7,9,11,13,15}; // default to y0 only, we want to cycle to all the coefficients
    vector<string> r_header = {"nmax", "theta", "y", "r1", "r2", "r3", "r4", "r5", "r6", "mu"};
    vector<vector<double>> coefs(nmax.size());

    for (int row = 0; row < (int)data.size(); ++row)
    {
        vector<double> yi(nmax[row]+3, 0.0);
        
        for (int i = 0; i < (int)nmax[row]+3; ++i)
            yi[i] = data[row][i];
        
        coefs[row] = converter.convert_w_theta(yi);
    }
    
    output_state_file("D(x)_newbasis.dat", r_header, coefs, nmax);
}

//============================================================================//
//============================================================================//
