//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
// 2026: Sara Evangelista added tight-coupling approximation 
//=============================================================================//

#include "freq_hierarchy.hpp"
#include "Initial_conditions.h"
#include "ODE_defs.hpp"
#include "ODE_defs_aniso.hpp"
#include "Cosmos.h"
#include "Integration_routines.h"

//============================================================================//
//
// Aniso setup
//
//============================================================================//
aniso_system::aniso_system(Cosmos* cosm_ptr, double k_in, aniso_system_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;

    k_Mpc=k_in;
    kv=k_in/const_Mpc; // [cm^-1]
    n_neutrino=max(pars.ell_max_nu, 4)+1;
    n_theta   =max(pars.ell_max_T , 4)+1;

    //------------------------------------------------------------------------
    // selections for numerical tight-coupling approximations
    //------------------------------------------------------------------------
    if (pars.ell_max_T == 1)
        tight_coupling_approx = 1; // only tight coupling with no damping effect
    else if (pars.ell_max_T == 2)
        tight_coupling_approx = 2; // tight coupling with damping effect (depends on polarization)
    else if (pars.ell_max_T == 3)
        tight_coupling_approx = 3; // set all modes ell>2 --> 0

    if(tight_coupling_approx !=0)
    {
        // check if mode is too large scale to use TC with damping
        if(kv/cosm->dtau_deta(1100.0)<=0.25) tight_coupling_approx=1;
        
        num_jac=1; // use numerical derivatives when TC solutions are called for
        n_theta=5; // limit equations for T and P to ell_max=5
    }
    //------------------------------------------------------------------------

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    if(pars.delta_e_model.compare(0, 9, "s2e_model")==0)
        rec_splines.initialise(pars.delta_e_model);

    if(pars.include_DXe) rec_sig2b.initialise();

    construct_visibility_function(2000);

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
}

//============================================================================//
int aniso_system::set_indices()
{
    int counter = 0;
    index_map["phi"] = counter++;
    index_map["delta_dm"] = counter++;
    index_map["v_dm"] = counter++;
    index_map["delta_b"] = counter++;
    index_map["v_b"] = counter++;
    
    for (int i{0}; i<n_neutrino; ++i)
        index_map["nu_" + to_string(i)] = counter++;
    
    for (int i{0}; i<n_theta; ++i)
        index_map["theta_" + to_string(i)] = counter++;
    
    if(pars.include_pol)
    {
        for (int i{0}; i<n_theta; ++i)
            index_map["thetaP_" + to_string(i)] = counter++;
    }
    
    index_phi = index_map["phi"];
    index_delta_dm = index_map["delta_dm"];
    index_v_dm = index_map["v_dm"];
    index_delta_b = index_map["delta_b"];
    index_v_b = index_map["v_b"];
    index_neutrino = index_map["nu_0"];
    index_theta = index_map["theta_0"];
    
    if(pars.include_pol)
        index_theta_P = index_map["thetaP_0"];

    return counter;
}

//============================================================================//
// check if ODE_def_signals stop
//============================================================================//
bool aniso_system::check_stop()
{
    return 0;
}

double aniso_system::check_Dz(double z)
{
    //if(z<50.0) return 0.01;
    //if(z<10.0) return 0.5;
    return z;
}

//============================================================================//
double ftau_func(double lz, void *p)
{
    double z=exp(lz);
    return -z*((aniso_system*) p)->dtau_dz_e(z);
}

void aniso_system::construct_visibility_function(int nz)
{
    vector<double> lzarr(nz), ltauz(nz), ldtauz_deta(nz), DNe_Ne_z(nz);
    lzmin_e=log(1.0e-4); lzmax_e=log(1.0e+4);
    init_xarr(lzmin_e, lzmax_e, lzarr, nz, 0, 0);
    
    double dlnz=lzarr[1]-lzarr[0];
    for(int iz=0; iz<nz; iz++)
    {
        double z=exp(lzarr[iz]);
        DNe_Ne_z[iz] = rec_sig2b.DNe_Ne(z, pars.sigma_r);
        bg.dtau_deta = cosm->dtau_deta(z) * (1.0+DNe_Ne_z[iz]);
        bg.r_s = cosm->r_s(z);
        update_deltae_terms(z, *cosm, bg, pars, rec_splines);
        ldtauz_deta[iz]=log(bg.dtau_deta*(1.0-bg.f3));
    }

    splines_e["DNe_Ne"]    = bspline(DNe_Ne_z.begin(), DNe_Ne_z.end(), lzmin_e, dlnz);
    splines_e["dtau_deta"] = bspline(ldtauz_deta.begin(), ldtauz_deta.end(), lzmin_e, dlnz);

    double epsInt=1.0e-6, epsabs=1.0e-40, a=lzmin_e;
    
    for(int iz=0; iz<nz; iz++)
        //ltauz[iz]=log(1.0e-8+Integrate_gk_GSL(6, a, lzarr[iz], epsInt, epsabs, ftau_func, this));
        ltauz[iz]=log(1.0e-8+Integrate_using_Patterson_adaptive(a, lzarr[iz], epsInt, epsabs, ftau_func, this));
    
    splines_e["tauz"] = bspline(ltauz.begin(), ltauz.end(), lzmin_e, dlnz);
}

double aniso_system::DNe_Ne(const double& z)
{
    double lz=max(min(log(z), lzmax_e), lzmin_e);
    return (is_in("DNe_Ne"s, splines_e) ? splines_e["DNe_Ne"](lz) : 0.0);
}

double aniso_system::dtau_deta_e(const double& z)
{
    double lz=max(min(log(z), lzmax_e), lzmin_e);
    return (is_in("dtau_deta"s, splines_e) ? exp(splines_e["dtau_deta"](lz)) : 0.0);
}

double aniso_system::tauz_e(const double& z)
{
    double lz=max(min(log(z), lzmax_e), lzmin_e);
    return (is_in("tauz"s, splines_e) ? exp(splines_e["tauz"](lz)) : 0.0);
}

//============================================================================//
void aniso_system::set_initial_conditions(double z, string sel)
{
    double ktau = k_Mpc*splines->eta(z);
    
    set_initial_conditions_all(ktau, z, cosm, index_phi,
                               index_delta_dm, index_v_dm,
                               index_delta_b, index_v_b,
                               index_theta, index_neutrino,
                               &_state.y[0], number_eqs, sel);
    
    // for checking stop criterion
    y_initial=_state.y;
}

//============================================================================//
void aniso_system::background_update(double z)
{
    if(bg.zv == z) return;

    bg.zv = z;
    bg.Hz = cosm->H(z);
    bg.a = 1.0/(1.0+z);
    bg.Hc = bg.a*bg.Hz/const_cl;
    bg.kappa = FOURPI*const_G*pow(bg.a/const_cl, 2.0);
    bg.R = cosm->R_bg(z);
    bg.dtau_deta = cosm->dtau_deta(z) * (1.0+DNe_Ne(z));
    bg.r_s    = splines->r_s(z);
    bg.g_visi = g_visi_e(z);
    bg.f_visi = f_visi_e(z);
    //bg.g_visi = splines->g_visi(z);
    //bg.f_visi = splines->f_visi(z);

    // new Thomson scattering terms
    update_deltae_terms(z, *cosm, bg, pars, rec_splines);

    bg.sig_s2 = pow(cosm->c_sb(z), 2.0);
    bg.eta = splines->eta(z)*const_Mpc;
    bg.deta_dz = cosm->deta_dz(z);
    bg.theta_cmb = cosm->ThetaCMB(z);

    bg.rho_dm = cosm->rho_dm(z);
    bg.rho_b = cosm->rho_baryon(z);
    bg.rho_g = cosm->rho_gamma(z);
    bg.rho_Nu = cosm->rho_Nu(z);

    bg.TCMB = cosm->TCMB(z);
    bg.NH = cosm->NH(z);
    bg.Xe = cosm->Xe(z);
}

//============================================================================//
void aniso_system::algebraic_update(double z, double* state, int col)
{
    algebraic_update_FH(z, kv, bg, pv,
                        index_phi, index_delta_dm, index_delta_b,
                        index_v_b, index_theta, index_neutrino, state, col);
}

//============================================================================//
// Psi terms
//============================================================================//
void aniso_system::add_Psi_terms(double Psi, double *f)
{
    double Hc =bg.Hc;
    
    f[index_phi       ] += Hc*Psi;
    f[index_v_dm      ] += kv*Psi;
    f[index_v_b       ] += kv*Psi;
    f[index_neutrino+1] += kv/3.0*Psi;
    f[index_theta   +1] += kv/3.0*Psi;

    return;
}

//============================================================================//
// Phi_dot terms
//============================================================================//
void aniso_system::add_Phidot_terms(double Phidot, double *f)

{
    f[index_delta_dm  ] += -3.0*Phidot;
    f[index_delta_b   ] += -3.0*Phidot;
    f[index_neutrino+0] += -Phidot;
    f[index_theta   +0] += -Phidot;
    
    return;
}
//============================================================================//
// Tight coupling approximation and damping effect for photons
//============================================================================//
void aniso_system::set_tight_coupling(double* state)
{
    //if(bg.zv<=1100.0) tight_coupling_approx=1;
    
    // save the input solution for later use
    for (int i{0}; i<number_eqs; ++i) saved_state[i]=state[i];

    // set all multipoles above ell_max to zero, and set polarization multipoles to zero
    for (int k{0}; k<n_theta; ++k)
    {
        if (k >= 3) state[index_theta+k] = 0.0;
        if(pars.include_pol) state[index_theta_P+k] = 0.0;
    }

    // kv / dtau_deta is adimensional, both in cm^-1
    if (tight_coupling_approx == 1) return; // only tight coupling with no damping effect    
    else if (tight_coupling_approx == 2)
    {
        state[index_theta+2] = (pars.include_pol ? 8.0/15.0 : 4.0/9.0) * kv/bg.dtau_deta * state[index_theta+1];
        
        if(pars.include_pol)
        {
            state[index_theta_P+0] = 5.0/4.0 * state[index_theta+2];
            state[index_theta_P+2] = 1.0/4.0 * state[index_theta+2]; // tight coupling with damping effect and polarization
        }
    }

    return;
}

void aniso_system::reset_tight_coupling(double* state, double* f, int col)
{
    // reset the input solution
    for (int i{0}; i<number_eqs; ++i) state[i]=saved_state[i];
    
    // reset f[i] for variables that are dropped in tight coupling limit
    for (int k{0}; k<n_theta; ++k)
    {
        if (k >= 3) f[index_theta+k] = 0.0;
        if(pars.include_pol) f[index_theta_P+k] = 0.0;
    }

    return;
}

//============================================================================//
// main ODE setup
//============================================================================//
void aniso_system::def_ODE_full(int, double z, double* state, double *f)
{
    
    double Phi     = state[index_phi    ];
    double vt_dm   = state[index_v_dm   ];
    double delta_b = state[index_delta_b];
    double vt_b    = state[index_v_b    ];

    // all terms related to Psi
    add_Psi_terms(pv.psi, f);

    // Phi equation
    f[index_phi] += ( bg.kappa*(pv.del_rho_m0+4.0*pv.del_rho_r0)-kv*kv*Phi )/(3.0*bg.Hc);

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
    add_Liouville_terms(kv, bg.eta, state, f, index_theta, n_theta);
    if(pars.include_pol) add_Liouville_terms(kv, bg.eta, state, f, index_theta_P, n_theta);

    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_terms(bg, state, f, pars.include_pol, index_v_b, index_theta, index_theta_P, n_theta);

    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void aniso_system::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    add_Psi_terms(pv.dpsi, f);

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
        f[index_v_b    ] +=-bg.Hc;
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

    add_Phidot_terms(f[index_phi], f);

    add_Liouville_jac_terms(kv, bg.eta, f, index_neutrino, n_neutrino, col);
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta, n_theta, col);
    if(pars.include_pol) add_Liouville_jac_terms(kv, bg.eta, f, index_theta_P, n_theta, col);

    add_Thomson_jac_terms(bg, f, pars.include_pol,
                          index_v_b, index_theta, index_theta_P,
                          n_theta, col);
    
    return;
}

//============================================================================//
// ODE evaluation
//============================================================================//
void aniso_system::def_ODE(int neq, double z, double* state, double *f, int col)
{
    background_update(z);

    if (tight_coupling_approx != 0)
        set_tight_coupling(state);

    algebraic_update(z, state, col);

   for (int i{0}; i<number_eqs; ++i)
        f[i] = 0.0;

    if (col < 0 || num_jac == 1)
        def_ODE_full(neq, z, state, f);
    else
        def_ODE_jac(neq, z, state, f, col);

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= bg.deta_dz;

    if (tight_coupling_approx != 0)
        reset_tight_coupling(state, f, col);
}

//============================================================================//
// sources for LOS
//============================================================================//
double aniso_system::get_j_00_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E) return 0.0;

    double phi_prime = _state.dy[index_phi]/bg.deta_dz;
    
    // this is d a^4 rho_r2/d eta and the derivative a^2 bg.rho_g --> -2 bg.rho_g Hc
    double del_rho_r2_prime=(bg.rho_g *_state.dy[index_theta   +2]
                            +bg.rho_Nu*_state.dy[index_neutrino+2])/bg.deta_dz;
    
    double psi_prime = -8.0*bg.kappa/kv/kv*(-2.0*pv.del_rho_r2*bg.Hc
                                                   +del_rho_r2_prime) - phi_prime;
    
    double S_00=bg.g_visi*(_state.y[index_theta] + pv.psi) + bg.f_visi*(psi_prime - phi_prime);
    
    // buggy first version of paper
    //if(pars.delta_e_model!="none")
    //    S_00+=bg.f_visi*bg.dtau_deta * (bg.f1-bg.f3) * 3.0*_state.y[index_theta+1];
    
    return S_00;
}

double aniso_system::get_j_10_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_10_source", "Did not recognise variable request");

    if (req == E) return 0.0;

    double S_10=bg.g_visi*(_state.y[index_v_b]);
    
    if(pars.delta_e_model!="none")
        //S_10+=bg.f_visi*bg.dtau_deta * (bg.f1-bg.f3) * (-_state.y[index_v_b]); // buggy first version of paper
        S_10+=bg.f_visi*bg.dtau_deta * (bg.f1-bg.f3) * (3.0*_state.y[index_theta+1]-_state.y[index_v_b]);

    return S_10;
}

double aniso_system::get_j_20_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_20_source", "Did not recognise variable request");

    if (req == E) return 0.0;

    // This is correct: 1/10*(T2+G0+G2) is the term that gives --> 1/2*(T2+G0+G2)
    // Also suggests 1/10*(T2-sqrt(6)E2) <==> 1/2*(T2+G0+G2) comparing to Hu and White
     
    double Theta2=_state.y[index_theta  +2];
    double G0    =(pars.include_pol ? _state.y[index_theta_P+0] : 0);
    double G2    =(pars.include_pol ? _state.y[index_theta_P+2] : 0);
    
    // use tight coupling solution for Theta2, G0 and G2
    if (tight_coupling_approx == 2)
    {
        Theta2 = 4.0/9.0 * kv/bg.dtau_deta * _state.y[index_theta+1];
        G0 = G2 = 0.0;
    }
    else if (tight_coupling_approx == 3)
    {
        Theta2 = 8.0/15.0 * kv/bg.dtau_deta * _state.y[index_theta+1];
        G0 = 5.0/4.0 * Theta2;
        G2 = 1.0/4.0 * Theta2;
    }

    double S_20=bg.g_visi*(Theta2+G0+G2)/2.0;
    
    if(pars.delta_e_model!="none")
        S_20+=-bg.f_visi*bg.dtau_deta * (bg.f2P-bg.f3) * (Theta2+G0+G2)/2.0;
    
    return S_20;
}

double aniso_system::get_j_22_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_22_source", "Did not recognise variable request");

    if (req == T) return 0.0;

    double Theta2=_state.y[index_theta  +2];
    double G0    =(pars.include_pol ? _state.y[index_theta_P+0] : 0);
    double G2    =(pars.include_pol ? _state.y[index_theta_P+2] : 0);

    // use tight coupling solution for Theta2, G0 and G2
    if (tight_coupling_approx == 2)
    {
        Theta2 = 4.0/9.0 * kv/bg.dtau_deta * _state.y[index_theta+1];
        G0 = G2 = 0.0;
    }
    else if (tight_coupling_approx == 3)
    {
        Theta2 = 8.0/15.0 * kv/bg.dtau_deta * _state.y[index_theta+1];
        G0 = 5.0/4.0 * Theta2;
        G2 = 1.0/4.0 * Theta2;
    }

    double S_22=bg.g_visi*(Theta2+G0+G2)/2.0;

    if(pars.delta_e_model!="none")
        S_22+=-bg.f_visi*bg.dtau_deta * (bg.f2P-bg.f3) * (Theta2+G0+G2)/2.0;

    return sqrt(6.0)*S_22;
}

//============================================================================//
// setup some return of redshift info from solver
//============================================================================//
vector<string> aniso_system::get_redshift_info_header()
{
    vector<string> dum;
    dum.push_back("z");
    dum.push_back("a=1/(1+z)");
    dum.push_back("zeta_e");
    dum.push_back("tau_c");
    dum.push_back("sigma_e");
    dum.push_back("f1");
    dum.push_back("f2");
    dum.push_back("f3");
    dum.push_back("f2P");
    dum.push_back("r_s [Mpc]");
    dum.push_back("Deta_c [Mpc]");
    dum.push_back("r_s/Deta_c");
    dum.push_back("g_visi");   // standard visibility
    dum.push_back("g_visi_e"); // the one used for the power spectra
    dum.push_back("dtau_deta");
    dum.push_back("Xe");
    dum.push_back("DXe_Xe");

    return dum;
}

vector<double> aniso_system::get_redshift_info()
{
    vector<double> dum;
    
    dum.push_back(bg.zv);
    dum.push_back(1.0/(1.0+bg.zv));
    dum.push_back(bg.zetae);
    dum.push_back(bg.tauc);
    dum.push_back(bg.sigmae);
    dum.push_back(bg.f1);
    dum.push_back(bg.f2);
    dum.push_back(bg.f3);
    dum.push_back(bg.f2P);
    dum.push_back(cosm->r_s(bg.zv)/const_Mpc);
    dum.push_back((bg.alpha==0 ? 0 : 1.0/bg.alpha/const_Mpc));
    dum.push_back(cosm->r_s(bg.zv)*bg.alpha);
    dum.push_back(splines->g_visi(bg.zv));
    dum.push_back(bg.g_visi);
    dum.push_back(bg.dtau_deta/pow(1.0+bg.zv, 2));
    dum.push_back(bg.Xe);
    dum.push_back(DNe_Ne(bg.zv));

    return dum;
}

//============================================================================//
//
// Aniso setup for tensor perturbations
//
//============================================================================//
aniso_system_tensor::aniso_system_tensor(Cosmos* cosm_ptr, double k_in, aniso_system_tensor_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;

    k_Mpc=k_in;
    kv=k_in/const_Mpc;
    n_TEB=max(pars.ell_max, 4)+1-2; // -2 for tensor mode l==2 <--> i = 0
    
    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
}

//============================================================================//
int aniso_system_tensor::set_indices()
{
    int counter = 0;
    
    index_map["h" ] = counter++;
    index_map["h'"] = counter++;

    for (int i=0; i<n_TEB; ++i)
        index_map["thetaT_" + to_string(i+2)] = counter++;
    
    for (int i=0; i<n_TEB; ++i)
        index_map["thetaE_" + to_string(i+2)] = counter++;

    for (int i=0; i<n_TEB; ++i)
        index_map["thetaB_" + to_string(i+2)] = counter++;

    index_h       = index_map["h"];
    index_theta_T = index_map["thetaT_2"];
    index_theta_E = index_map["thetaE_2"];
    index_theta_B = index_map["thetaB_2"];

    return counter;
}

//============================================================================//
// check if ODE_def_signals stop
//============================================================================//
bool aniso_system_tensor::check_stop()
{
    return 0;
}

//============================================================================//
void aniso_system_tensor::set_initial_conditions(double z, string sel)
{
    for (int i{0}; i<number_eqs; ++i) _state.y[i] = 0.0;

    // only set initial tensor amplitude
    _state.y[index_h]=1.0;
    
    // for checking stop criterion
    y_initial=_state.y;
}

//============================================================================//
void aniso_system_tensor::background_update(double z)
{
    if(bg.zv == z) return;

    bg.zv = z;
    bg.Hz = cosm->H(z);
    bg.a = 1.0/(1.0+z);
    bg.Hc = bg.a*bg.Hz/const_cl;
    bg.kappa = FOURPI*const_G*pow(bg.a/const_cl, 2.0);
    bg.R = cosm->R_bg(z);
    bg.dtau_deta = cosm->dtau_deta(z);
    bg.r_s    = splines->r_s(z);
    bg.g_visi = splines->g_visi(z);
    bg.f_visi = splines->f_visi(z);

    bg.eta = splines->eta(z)*const_Mpc;
    bg.deta_dz = cosm->deta_dz(z);
    bg.theta_cmb = cosm->ThetaCMB(z);

    bg.rho_dm = cosm->rho_dm(z);
    bg.rho_b = cosm->rho_baryon(z);
    bg.rho_g = cosm->rho_gamma(z);
    bg.rho_Nu = cosm->rho_Nu(z);

    bg.TCMB = cosm->TCMB(z);
    bg.NH = cosm->NH(z);
    bg.Xe = cosm->Xe(z);
}

//============================================================================//
// main ODE setup
//============================================================================//
void aniso_system_tensor::def_ODE_full(int, double z, double* state, double *f)
{
    // evolution of free tensor amplitude
    f[index_h  ]= state[index_h+1];
    f[index_h+1]=-kv*kv*state[index_h]-2.0*bg.Hc*state[index_h+1];

    // all Liouville terms for photons
    add_Liouville_terms_tensor(kv, bg.eta, state, f, index_theta_T, n_TEB, 2, 0);
    add_Liouville_terms_tensor(kv, bg.eta, state, f, index_theta_E, n_TEB, 2, 2);
    add_Liouville_terms_tensor(kv, bg.eta, state, f, index_theta_B, n_TEB, 2, 2);
    
    // all Liouville diagonal terms for E & B
    for(int l=2; l<n_TEB+2; l++)
    {
        f[index_theta_E+l-2] += -kv*4.0/(1.0*l*(l+1))*state[index_theta_B+l-2];
        f[index_theta_B+l-2] +=  kv*4.0/(1.0*l*(l+1))*state[index_theta_E+l-2];
    }
    
    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_terms_tensor(bg, state, f, n_TEB, index_h,
                             index_theta_T, index_theta_E, index_theta_B);

    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void aniso_system_tensor::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    if(col==index_h)
    {
        f[index_h+1]=-kv*kv;
    }
    else if(col==index_h+1)
    {
        f[index_h  ]= 1.0;
        f[index_h+1]=-2.0*bg.Hc;
    }

    // all Liouville terms for photons
    add_Liouville_jac_terms_tensor(kv, bg.eta, f, index_theta_T, n_TEB, 2, 0, col);
    add_Liouville_jac_terms_tensor(kv, bg.eta, f, index_theta_E, n_TEB, 2, 2, col);
    add_Liouville_jac_terms_tensor(kv, bg.eta, f, index_theta_B, n_TEB, 2, 2, col);
    
    // all Liouville diagonal terms for E & B
    if(col>=index_theta_E && col<index_theta_E+n_TEB)
    {
        int l=col-index_theta_E+2;
        f[index_theta_B+l-2] += kv*4.0/(1.0*l*(l+1));
    }
    else if(col>=index_theta_B && col<index_theta_B+n_TEB)
    {
        int l=col-index_theta_B+2;
        f[index_theta_E+l-2] +=-kv*4.0/(1.0*l*(l+1));
    }

    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_jac_terms_tensor(bg, f, n_TEB, index_h,
                                 index_theta_T, index_theta_E, index_theta_B, col);
    
    return;
}

//============================================================================//
// ODE evaluation
//============================================================================//
void aniso_system_tensor::def_ODE(int neq, double z, double* state, double *f, int col)
{
    background_update(z);

    for (int i{0}; i<number_eqs; ++i) f[i] = 0.0;

    if (col < 0 || num_jac == 1)
        def_ODE_full(neq, z, state, f);
    else
        def_ODE_jac(neq, z, state, f, col);

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= bg.deta_dz;
}

//============================================================================//
// sources for LOS
//============================================================================//
double aniso_system_tensor::get_j_22_source(PS_request req)
{
    if (req != T && req != E && req != B)
        throw_error("aniso_system_tensor::get_j_22_source", "Did not recognise variable request");
    
    if (req == T)
    {
        double hdot  =_state.y[index_h+1];
        double P2=0.1*(_state.y[index_theta_T]-sqrt(6.0)*_state.y[index_theta_E]);
        return bg.g_visi*P2-bg.f_visi*hdot;
    }

    return 0;
}

double aniso_system_tensor::get_e_2_source(PS_request req)
{
    if (req != T && req != E && req != B)
        throw_error("aniso_system_tensor::get_e_2_source", "Did not recognise variable request");
    
    if (req == E)
    {
        double P2=0.1*(_state.y[index_theta_T]-sqrt(6.0)*_state.y[index_theta_E]);
        return -sqrt(6.0)*bg.g_visi*P2;;
    }

    return 0;
}

double aniso_system_tensor::get_b_2_source(PS_request req)
{
    if (req != T && req != E && req != B)
        throw_error("aniso_system_tensor::get_e_2_source", "Did not recognise variable request");
    
    if (req == B)
    {
        double P2=0.1*(_state.y[index_theta_T]-sqrt(6.0)*_state.y[index_theta_E]);
        return -sqrt(6.0)*bg.g_visi*P2;;
    }

    return 0;
}

//============================================================================//
// setup some return of redshift info from solver
//============================================================================//
vector<string> aniso_system_tensor::get_redshift_info_header()
{
    vector<string> dum;
    dum.push_back("z");
    dum.push_back("a=1/(1+z)");
    dum.push_back("g_visi");   // standard visibility

    return dum;
}

vector<double> aniso_system_tensor::get_redshift_info()
{
    vector<double> dum;
    
    dum.push_back(bg.zv);
    dum.push_back(1.0/(1.0+bg.zv));
    dum.push_back(bg.g_visi);

    return dum;
}


//============================================================================//
//============================================================================//
