//============================================================================//
// Author: Jens Chluba (Feb 2025)
// Last modification: Feb 2025
// University of Manchester
// All rights reserved.
//============================================================================//

//============================================================================//
// standard anisotropy definition with electron fluctuations
//============================================================================//
aniso_system_deltae::aniso_system_deltae(Cosmos* cosm, double k_in,
                                         int n_nu_in, int n_th_in, int int_np,
                                         bool include_pol):
FH_ODE_def{}, cosm{cosm}, k_Mpc{k_in}, kv{k_in/const_Mpc},
n_neutrino{max(n_nu_in, 4)}, n_theta{max(n_th_in, 4)}, n_p{max(int_np, 0)},
include_pol{include_pol}
{
    num_jac = 0;

    splines = &(spline_cache::get_instance());
    if(!splines->check_initialised()) splines->initialise(*cosm);

    set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::initialise();
}

void aniso_system_deltae::set_indices()
{
    int counter = 0;
    
    for(int p=0; p<=n_p; p++)
    {
        string plabel=(p==0 ? "" : "_"+to_string(p));
        
        index_map["phi" + plabel] = counter++;
        index_map["delta_dm" + plabel] = counter++;
        index_map["v_dm" + plabel] = counter++;
        index_map["delta_b" + plabel] = counter++;
        index_map["v_b" + plabel] = counter++;
        
        for (int i{0}; i<n_neutrino; ++i)
            index_map["nu" + plabel + "_" + to_string(i)] = counter++;
        
        for (int i{0}; i<n_theta; ++i)
            index_map["theta" + plabel + "_" + to_string(i)] = counter++;
        
        if (include_pol)
        {
            for (int i{0}; i<n_theta; ++i)
                index_map["thetaP" + plabel + "_" + to_string(i)] = counter++;
        }
        
        // save indices for simpler calling
        index_phi.push_back(index_map["phi" + plabel]);
        index_delta_dm.push_back(index_map["delta_dm" + plabel]);
        index_v_dm.push_back(index_map["v_dm" + plabel]);
        index_delta_b.push_back(index_map["delta_b" + plabel]);
        index_v_b.push_back(index_map["v_b" + plabel]);
        
        index_neutrino.push_back(index_map["nu" + plabel+"_0"]);
        index_theta.push_back(index_map["theta" + plabel+"_0"]);
        
        if (include_pol)
            index_theta_P.push_back(index_map["thetaP" + plabel+"_0"]);
    }
    
    FH_ODE_def::set_neq(counter);
    //if(n_p>1) FH_ODE_def::set_nOAE(counter-index_phi[1]);
}

//============================================================================//
// initial conditions
//============================================================================//
void aniso_system_deltae::set_initial_conditions(double z, string sel)
{
    if(sel=="adiabatic")
    {
        // Ma & Bertschinger -> C = 0.5
        double ktau = k_Mpc*splines->eta(z);
        double R_Nu = cosm->R_Nu(z);
        double psi = 10.0/(15.0+4.0*R_Nu);
        double delta_g = -2.0*psi;
        double theta_c = 1.0/2.0*ktau*psi;
        double A_zeta = 1.0;
        
        for (int i{0}; i<number_eqs; ++i) _state.y[i] = 0.0;
        
        // phi
        _state.y[index_phi[0]] = -(1.0+2.0/5.0*R_Nu)*psi*A_zeta;
        // delta_dm
        _state.y[index_delta_dm[0]] = 3.0/4.0*delta_g*A_zeta;
        // v_dm
        _state.y[index_v_dm[0]] = theta_c*A_zeta;
        // delta_b
        _state.y[index_delta_b[0]] = 3.0/4.0*delta_g*A_zeta;
        // v_b
        _state.y[index_v_b[0]] = theta_c*A_zeta;
        
        // neutrino_0
        _state.y[index_neutrino[0]+0] += delta_g/4.0*A_zeta;
        // neutrino_1
        _state.y[index_neutrino[0]+1] += theta_c/3.0*A_zeta;
        // neutrino_2
        _state.y[index_neutrino[0]+2] += ktau*theta_c/15.0*A_zeta;
        
        // theta_0
        _state.y[index_theta[0]+0] = delta_g/4.0*A_zeta;
        // theta_1
        _state.y[index_theta[0]+1] = theta_c/3.0*A_zeta;
    }

    else throw_error("aniso_system::set_initial_conditions", "initial condition unknown", 1);
}

//============================================================================//
// background update that does not have to be done every time
//============================================================================//
void aniso_system_deltae::background_update(double z)
{
    if(background.zv == z) return;

    background.zv = z;
    background.Hz = cosm->H(z);
    background.a = 1.0/(1.0+z);
    background.Hc = background.a*background.Hz/const_cl;
    background.kappa = FOURPI*const_G*pow(background.a/const_cl, 2.0);
    background.R = cosm->R_bg(z);
    background.dtau_deta = cosm->dtau_deta(z);

    // new Thomson scattering terms
    update_deltae_terms(z, background, *cosm, include_pol);
    background.f1=background.f2=background.f3=background.fP2=0.0;
    
    background.sig_s2 = pow(cosm->c_sb(z), 2.0);
    background.eta = splines->eta(z)*const_Mpc;
    background.deta_dz = cosm->deta_dz(z);
    background.theta_cmb = cosm->ThetaCMB(z);

    background.rho_dm = cosm->rho_dm(z);
    background.rho_b = cosm->rho_baryon(z);
    background.rho_g = cosm->rho_gamma(z);
    background.rho_Nu = cosm->rho_Nu(z);

    background.TCMB = cosm->TCMB(z);
    background.NH = cosm->NH(z);
}

//============================================================================//
// algebraic update that does not have to be done every time
//============================================================================//
void aniso_system_deltae::algebraic_update(int p, double z, double* state, int col)
{
    background.dpsi = 0.0;

    if(col<0)
    {
        double phi      = state[index_phi     [p]];
        double delta_dm = state[index_delta_dm[p]];
        double delta_b  = state[index_delta_b [p]];
        double neut_0   = state[index_neutrino[p]+0];
        double neut_2   = state[index_neutrino[p]+2];
        double theta_0  = state[index_theta   [p]+0];
        double theta_2  = state[index_theta   [p]+2];

        background.del_rho_m0 = background.rho_dm*delta_dm + background.rho_b *delta_b;
        background.del_rho_r0 = background.rho_g *theta_0  + background.rho_Nu*neut_0;
        background.del_rho_r2 = background.rho_g *theta_2  + background.rho_Nu*neut_2;

        background.psi = -8.0*background.kappa/kv/kv*background.del_rho_r2 - phi;
    }
    else if(col==index_phi[p])
    {
        background.dpsi = -1.0;
    }
    else if(col==index_theta[p]+2)
    {
        background.dpsi = -8.0*background.kappa/kv/kv*background.rho_g;
    }
    else if(col==index_neutrino[p]+2)
    {
        background.dpsi = -8.0*background.kappa/kv/kv*background.rho_Nu;
    }
}

//============================================================================//
// ODE evaluation
//============================================================================//
void aniso_system_deltae::def_ODE(int neq, double z, double* state, double *f, int col)
{
    background_update(z);

    for (int i{0}; i<number_eqs; ++i)
        f[i] = 0.0;

    if (col < 0 || num_jac == 1)
        def_ODE_full(neq, z, state, f);
    else
        def_ODE_jac(neq, z, state, f, col);

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= background.deta_dz;
}

//============================================================================//
// Psi terms
//============================================================================//
void aniso_system_deltae::add_Psi_terms(int p, double Psi, double *f)
{
    double Hc =background.Hc;
    
    f[index_phi [p]] += Hc*Psi;
    f[index_v_dm[p]] += kv*Psi;
    f[index_v_b [p]] += kv*Psi;
    f[index_neutrino[p]+1] += kv/3.0*Psi;
    f[index_theta   [p]+1] += kv/3.0*Psi;

    return;
}

//============================================================================//
// Phi_dot terms
//============================================================================//
void aniso_system_deltae::add_Phidot_terms(int p, double Phidot, double *f)

{
    f[index_delta_dm[p]  ] += -3.0*Phidot;
    f[index_delta_b [p]  ] += -3.0*Phidot;
    f[index_neutrino[p]+0] += -Phidot;
    f[index_theta   [p]+0] += -Phidot;
    
    return;
}

//============================================================================//
// main ODE setup
//============================================================================//
void aniso_system_deltae::def_ODE_full(int, double z, double* state, double *f)
{
    bg_quantities &bg = background;

    for(int p=0; p<=n_p; p++)
    {
        // uses one background variable to communicate dependence on psi
        algebraic_update(p, z, state, -1);

        double Phi = state[index_phi[p]];
        double vt_dm = state[index_v_dm[p]];
        double delta_b = state[index_delta_b[p]];
        double vt_b = state[index_v_b[p]];
        
        // all terms related to Psi
        add_Psi_terms(p, bg.psi, f); // TODO check
        
        // Phi equation
        f[index_phi[p]] += (bg.kappa*(bg.del_rho_m0+4.0*bg.del_rho_r0)-kv*kv*Phi)/(3.0*bg.Hc);
        
        // DM equations
        f[index_delta_dm[p]] += - kv*vt_dm;
        f[index_v_dm    [p]] += -bg.Hc*vt_dm;
        
        // baryon equations
        f[index_delta_b[p]] += - kv*vt_b;
        f[index_v_b    [p]] += -bg.Hc*vt_b+kv*bg.sig_s2*delta_b;
        
        // add all terms from Phi
        add_Phidot_terms(p, f[index_phi[p]], f);
        
        // all Liouville terms for nu and photons
        add_Liouville_terms(kv, bg.eta, state, f, index_neutrino[p], n_neutrino);
        add_Liouville_terms(kv, bg.eta, state, f, index_theta   [p], n_theta);
        if(include_pol) add_Liouville_terms(kv, bg.eta, state, f, index_theta_P[p], n_theta);
        
        // these are all the Thomson terms, including polarization corrections if activated
        add_Thomson_terms(bg, state, f, include_pol, index_v_b[p], index_theta[p], index_theta_P[p], n_theta);
    }
    
    //============================================================================//
    // perturbative correction treatment
    //============================================================================//
    if(n_p==1)
    {
        double Gzeta=bg.dtau_deta*bg.zetae;

        f[index_v_b  [1]  ] += -Gzeta * (1.0+bg.R)/bg.R/bg.R * (state[index_theta[0]+1]-state[index_v_b[0]]/3.0);
        f[index_theta[1]+1] +=  Gzeta * (1.0+bg.R)/bg.R      * (state[index_theta[0]+1]-state[index_v_b[0]]/3.0);
        
        if(include_pol)
        {
            f[index_theta[1]+2] += Gzeta * (+87.0/100.0 * state[index_theta  [0]+2]
                                            -13.0/100.0 * state[index_theta_P[0]+0]
                                            -13.0/100.0 * state[index_theta_P[0]+2]);
            
            f[index_theta_P[1]+0] += Gzeta * (-13.0/20.0 * state[index_theta  [0]+2]
                                              + 7.0/20.0 * state[index_theta_P[0]+0]
                                              -13.0/20.0 * state[index_theta_P[0]+2]);
            
            f[index_theta_P[1]+1] += Gzeta*state[index_theta_P[0]+1];

            f[index_theta_P[1]+2] += Gzeta * (-13.0/100.0 * state[index_theta  [0]+2]
                                              -13.0/100.0 * state[index_theta_P[0]+0]
                                              +87.0/100.0 * state[index_theta_P[0]+2]);
            
            for(int l=3; l<n_theta; l++) f[index_theta_P[1]+l] += Gzeta*state[index_theta_P[0]+l];
        }
        else f[index_theta[1]+2] += Gzeta * 81.0/100.0 * state[index_theta  [0]+2];
        
        for(int l=3; l<n_theta; l++) f[index_theta[1]+l] += Gzeta*state[index_theta[0]+l];
    }
    
    //============================================================================//
    // coupled moments
    //============================================================================//
    if(n_p>1)
    {
        int neq_single=index_phi[1]-index_phi[0];
        double dtau_deta=bg.dtau_deta;
        double R        =bg.R;

        //cout << bg.alpha << " " << dtau_deta << " " << dtau_deta/(1.0e-20 + bg.alpha) << endl;
        
        // decorrelation terms
        for(int p=1; p<=n_p; p++)
            for(int i=0; i<neq_single; i++)
                f[index_phi[p]+i]+=-bg.alpha*p*state[index_phi[p]+i];

        // sourcing term
        for(int p=2; p<=n_p; p++)
            for(int i=0; i<neq_single; i++)
                f[index_phi[p]+i]+= bg.alpha*p*(p-1.0)*pow(bg.sigmae, 2)*state[index_phi[p-2]+i];

        // B term
        for(int p=0; p<=n_p-1; p++)
        {
            double vt_b    = state[index_v_b  [p+1]  ];
            double Theta1  = state[index_theta[p+1]+1];
            double Theta2  = state[index_theta[p+1]+2];
            
            // baryon velocity equation
            f[index_v_b[p]] += 3.0*dtau_deta/R*(Theta1-vt_b/3.0);
            
            // photon temperature terms
            f[index_theta[p]+1] += -dtau_deta *(Theta1-vt_b/3.0);
            f[index_theta[p]+2] += -0.9*dtau_deta*Theta2;
            
            for(int l=3; l<n_theta; l++)
                f[index_theta[p]+l] += -dtau_deta*state[index_theta[p+1]+l];
            
            if(include_pol)
            {
                double G0 = state[index_theta_P[p+1]+0];
                double G1 = state[index_theta_P[p+1]+1];
                double G2 = state[index_theta_P[p+1]+2];
                
                f[index_theta[p]  +2] += 0.1*dtau_deta * (G0+G2);
                
                f[index_theta_P[p]+0] += -dtau_deta*(G0-0.5*(Theta2+G0+G2));
                f[index_theta_P[p]+1] += -dtau_deta* G1;
                f[index_theta_P[p]+2] += -dtau_deta*(G2-0.1*(Theta2+G0+G2));
                
                for(int l=3; l<n_theta; l++)
                    f[index_theta_P[p]+l] += -dtau_deta*state[index_theta_P[p+1]+l];
            }
        }
    }
    
    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void aniso_system_deltae::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    bg_quantities &bg = background;

    for(int p=0; p<=n_p; p++)
    {
        // uses one background variable to communicate dependence on psi
        algebraic_update(p, z, state, col);
        
        add_Psi_terms(p, bg.dpsi, f);
        
        if(col==index_phi[p])
        {
            f[index_phi[p]] +=-kv*kv/(3.0*bg.Hc);
        }
        else if(col==index_delta_dm[p])
        {
            f[index_phi[p]] +=bg.kappa*bg.rho_dm/(3.0*bg.Hc);
        }
        else if(col==index_v_dm[p])
        {
            f[index_delta_dm[p]] +=-kv;
            f[index_v_dm    [p]] +=-bg.Hc;
        }
        else if(col==index_delta_b[p])
        {
            f[index_phi[p]] +=bg.kappa*bg.rho_b/(3.0*bg.Hc);
            
            f[index_v_b[p]] +=kv*bg.sig_s2;
        }
        else if(col==index_v_b[p])
        {
            f[index_delta_b[p]] +=-kv;
            f[index_v_b    [p]] +=-bg.Hc;
        }
        else if(col==index_neutrino[p]+0)
        {
            f[index_phi[p]] +=bg.kappa*4.0*bg.rho_Nu/(3.0*bg.Hc);
        }
        else if(col==index_theta[p])
        {
            // Phi equation
            f[index_phi[p]] +=bg.kappa*4.0*bg.rho_g/(3.0*bg.Hc);
        }
        
        add_Phidot_terms(p, f[index_phi[p]], f);
        
        add_Liouville_jac_terms(kv, bg.eta, f, index_neutrino[p], n_neutrino, col);
        add_Liouville_jac_terms(kv, bg.eta, f, index_theta   [p], n_theta, col);
        if(include_pol) add_Liouville_jac_terms(kv, bg.eta, f, index_theta_P[p], n_theta, col);
        
        add_Thomson_jac_terms(bg, f, include_pol,
                              index_v_b[p], index_theta[p], index_theta_P[p],
                              n_theta, col);
    }

    //============================================================================//
    // perturbative correction treatment
    //============================================================================//
    if(n_p==1)
    {
        double Gzeta=bg.dtau_deta*bg.zetae;
        
        if(col==index_v_b[0])
        {
            f[index_v_b  [1]  ] += -Gzeta * (1.0+bg.R)/bg.R/bg.R * (-1.0/3.0);
            f[index_theta[1]+1] +=  Gzeta * (1.0+bg.R)/bg.R      * (-1.0/3.0);
        }
        else if(col==index_theta[0]+1)
        {
            f[index_v_b  [1]  ] += -Gzeta * (1.0+bg.R)/bg.R/bg.R;
            f[index_theta[1]+1] +=  Gzeta * (1.0+bg.R)/bg.R     ;
        }
        else if(col==index_theta[0]+2)
        {
            if(include_pol)
            {
                f[index_theta[1]+2] += Gzeta * (+87.0/100.0);
                
                f[index_theta_P[1]+0] += Gzeta * (-13.0/20.0);
                
                f[index_theta_P[1]+2] += Gzeta * (-13.0/100.0);
            }
            else f[index_theta[1]+2] += Gzeta * 81.0/100.0;
        }
        
        if(include_pol)
        {
            if(col==index_theta_P[0]+0)
            {
                f[index_theta[1]+2] += Gzeta * (-13.0/100.0);
                
                f[index_theta_P[1]+0] += Gzeta * (7.0/20.0);
                
                f[index_theta_P[1]+2] += Gzeta * (-13.0/100.0);
            }

            if(col==index_theta_P[0]+1) f[index_theta_P[1]+1] += Gzeta;

            if(col==index_theta_P[0]+2)
            {
                    f[index_theta[1]+2] += Gzeta * (-13.0/100.0);
                    
                    f[index_theta_P[1]+0] += Gzeta * (-13.0/20.0);
                    
                    f[index_theta_P[1]+2] += Gzeta * (+87.0/100.0);
            }
            
            if(col>=index_theta_P[0]+3 && col<index_theta_P[0]+n_theta)
                f[index_theta[1]+col-index_theta_P[0]] += Gzeta;
        }
        
        if(col>=index_theta[0]+3 && col<index_theta[0]+n_theta)
            f[index_theta[1]+col-index_theta[0]] += Gzeta;
    }
    
    //============================================================================//
    // coupled moments
    //============================================================================//
    if(n_p>1)
    {
        int neq_single=index_phi[1]-index_phi[0];
        double dtau_deta=bg.dtau_deta;
        double R        =bg.R;

        // decorrelation terms
        for(int p=1; p<=n_p; p++)
            if(index_phi[p]<=col && col<index_phi[p]+neq_single)
                f[index_phi[p]+col-index_phi[p]]+=-bg.alpha*p;

        // sourcing term
        for(int p=2; p<=n_p; p++)
            if(index_phi[p-2]<=col && col<index_phi[p-2]+neq_single)
                f[index_phi[p]+col-index_phi[p-2]]+= bg.alpha*p*(p-1.0)*pow(bg.sigmae, 2);

        // B term
        for(int p=0; p<=n_p-1; p++)
        {
            if(col==index_v_b[p+1])
            {
                f[index_v_b  [p]  ] += 3.0*dtau_deta/R*(-1.0/3.0);
                f[index_theta[p]+1] +=    -dtau_deta  *(-1.0/3.0);
            }

            if(col==index_theta[p+1]+1)
            {
                f[index_v_b  [p]  ] += 3.0*dtau_deta/R;
                f[index_theta[p]+1] +=    -dtau_deta;
            }

            if(col==index_theta[p+1]+2) f[index_theta[p]+2] += -0.9*dtau_deta;
            
            if(col>=index_theta[p+1]+3 && col<index_theta[p+1]+n_theta)
                f[index_theta[p]+col-index_theta[p+1]] += -dtau_deta;
            
            if(include_pol)
            {
                if(col==index_theta[p+1]+2)
                {
                    f[index_theta_P[p]+0] += -dtau_deta*(-0.5);
                    f[index_theta_P[p]+2] += -dtau_deta*(-0.1);
                }

                if(col==index_theta_P[p+1]+0)
                {
                    f[index_theta[p]  +2] += 0.1*dtau_deta;
                    
                    f[index_theta_P[p]+0] += -dtau_deta*(1.0-0.5);
                    f[index_theta_P[p]+2] += -dtau_deta*(-0.1);
                }

                if(col==index_theta_P[p+1]+1) f[index_theta_P[p]+1] += -dtau_deta;

                if(col==index_theta_P[p+1]+2)
                {
                    f[index_theta[p]  +2] += 0.1*dtau_deta;
                    
                    f[index_theta_P[p]+0] += -dtau_deta*(-0.5);
                    f[index_theta_P[p]+2] += -dtau_deta*(1.0-0.1);
                }
                
                if(col>=index_theta_P[p+1]+3 && col<index_theta_P[p+1]+n_theta)
                    f[index_theta_P[p]+col-index_theta_P[p+1]] += -dtau_deta;
            }
        }
    }
    
    return;
}

//============================================================================//
// sources for LOS
//============================================================================//
double aniso_system_deltae::get_j_00_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E)
        return 0.0;

    // TODO: need to make sure to update p=0 moments with background
    //background_update(z);
    //algebraic_update(0, z, state, 0);

    bg_quantities &bg = background;

    double phi_prime = _state.dy[index_phi[0]]/bg.deta_dz;
    
    double del_rho_r2_prime=(bg.rho_g *_state.dy[index_theta[0]   +2]
                            +bg.rho_Nu*_state.dy[index_neutrino[0]+2])/bg.deta_dz;
    
    double psi_prime = -8.0*bg.kappa/kv/kv*(-2.0*bg.del_rho_r2*bg.Hc
                                                   +del_rho_r2_prime) - phi_prime;

    return _state.y[index_theta[0]] + bg.psi + (psi_prime - phi_prime)/bg.dtau_deta;
}

double aniso_system_deltae::get_j_10_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E)
        return 0.0;

    return _state.y[index_v_b[0]];
}

double aniso_system_deltae::get_j_20_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E)
        return 0.0;

    // This is correct: 1/10*(T2+G0+G2) is the term that gives --> 1/2*(T2+G0+G2)
    return (_state.y[index_theta[0]+2]+_state.y[index_theta_P[0]]+_state.y[index_theta_P[0]+2])/2.0;
}

double aniso_system_deltae::get_j_22_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_22_source", "Did not recognise variable request");

    if (req == E) // TODO: is coefficient correct?
        return pow(6.0, 0.5)/2.0*(_state.y[index_theta[0]+2]
                                 +_state.y[index_theta_P[0]]
                                 +_state.y[index_theta_P[0]+2]);

    return 0.0;
}

//============================================================================//
//============================================================================//
