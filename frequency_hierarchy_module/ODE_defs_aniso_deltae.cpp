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
                                         aniso_system_deltae_pars pars):
FH_ODE_def{}, cosm{cosm}, pars{pars}
{
    num_jac = 0;
    
    k_Mpc=k_in;
    kv=k_in/const_Mpc;
    n_neutrino=max(pars.ell_max_nu, 4);
    n_theta   =max(pars.ell_max_T , 4);
    n_p       =max(pars.pmax, 0);
    
    shift=(pars.moment_model=="X" ? 0 : 1); // add Xbar treatment first

    splines = &(spline_cache::get_instance());
    if(!splines->check_initialised()) splines->initialise(*cosm);

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
    //if(n_p>1) FH_ODE_def::set_nOAE(counter-index_phi[1]);
}

int aniso_system_deltae::set_indices()
{
    int counter = 0;
    
    for(int p=0; p<=n_p+shift; p++)
    {
        string plabel=(p==0 ? "" : "_"+to_string(p-shift));
        
        index_map["phi"      + plabel] = counter++;
        index_map["delta_dm" + plabel] = counter++;
        index_map["v_dm"     + plabel] = counter++;
        index_map["delta_b"  + plabel] = counter++;
        index_map["v_b"      + plabel] = counter++;
        
        for (int i{0}; i<n_neutrino; ++i)
            index_map["nu" + plabel + "_" + to_string(i)] = counter++;
        
        for (int i{0}; i<n_theta; ++i)
            index_map["theta" + plabel + "_" + to_string(i)] = counter++;
        
        if(pars.include_pol)
        {
            for (int i{0}; i<n_theta; ++i)
                index_map["thetaP" + plabel + "_" + to_string(i)] = counter++;
        }
        
        // same single system size for later use
        if(p==0) neq_single=counter;
        
        // save indices for simpler calling
        index_phi.push_back(index_map["phi" + plabel]);
        index_delta_dm.push_back(index_map["delta_dm" + plabel]);
        index_v_dm.push_back(index_map["v_dm" + plabel]);
        index_delta_b.push_back(index_map["delta_b" + plabel]);
        index_v_b.push_back(index_map["v_b" + plabel]);
        
        index_neutrino.push_back(index_map["nu" + plabel+"_0"]);
        index_theta.push_back(index_map["theta" + plabel+"_0"]);
        
        if(pars.include_pol)
            index_theta_P.push_back(index_map["thetaP" + plabel+"_0"]);
    }

    return counter;
}

//============================================================================//
// initial conditions
//============================================================================//
void aniso_system_deltae::set_initial_conditions(double z, string sel)
{
    for(int i{0}; i<number_eqs; ++i) _state.y[i] = 0.0;
    
    if(sel=="adiabatic")
    {
        // Ma & Bertschinger -> C = 0.5
        double ktau = k_Mpc*splines->eta(z);
        double R_Nu = cosm->R_Nu(z);
        double psi = 10.0/(15.0+4.0*R_Nu);
        double delta_g = -2.0*psi;
        double theta_c = 1.0/2.0*ktau*psi;
        double A_zeta = 1.0;
        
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
    background.r_s = splines->r_s(z);
    background.g_visi = splines->g_visi(z);

    // new Thomson scattering terms
    update_deltae_terms(z, *cosm, background, pars);
    Lambda=compute_Lambda(background.sigmae, pars);
    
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
// Psi terms
//============================================================================//
void aniso_system_deltae::add_Psi_terms(int p, double Psi, double *f)
{
    double Hc =background.Hc;
    
    f[index_phi     [p]  ] += Hc*Psi;
    f[index_v_dm    [p]  ] += kv*Psi;
    f[index_v_b     [p]  ] += kv*Psi;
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
// main ODE setup -- A matrix
//============================================================================//
void aniso_system_deltae::def_eval_A(int p, double z, double* state, double *f)
{
    bg_quantities &bg = background;

    // uses one background variable to communicate dependence on psi
    algebraic_update(p, z, state, -1);
    
    double Phi     = state[index_phi    [p]];
    double vt_dm   = state[index_v_dm   [p]];
    double delta_b = state[index_delta_b[p]];
    double vt_b    = state[index_v_b    [p]];
    
    // all terms related to Psi
    add_Psi_terms(p, bg.psi, f);
    
    // Phi equation
    f[index_phi[p]] += (bg.kappa*(bg.del_rho_m0+4.0*bg.del_rho_r0)-kv*kv*Phi)/(3.0*bg.Hc);
    
    // DM equations
    f[index_delta_dm[p]] += -kv   *vt_dm;
    f[index_v_dm    [p]] += -bg.Hc*vt_dm;
    
    // baryon equations
    f[index_delta_b[p]] += -kv   *vt_b;
    f[index_v_b    [p]] += -bg.Hc*vt_b+kv*bg.sig_s2*delta_b;
    
    // add all terms from Phi
    add_Phidot_terms(p, f[index_phi[p]], f);
    
    // all Liouville terms for nu and photons
    add_Liouville_terms(kv, bg.eta, state, f, index_neutrino[p], n_neutrino);
    add_Liouville_terms(kv, bg.eta, state, f, index_theta   [p], n_theta);
    if(pars.include_pol) add_Liouville_terms(kv, bg.eta, state, f, index_theta_P[p], n_theta);
    
    return;
}

//============================================================================//
// main jacobian setup -- A matrix
//============================================================================//
void aniso_system_deltae::def_eval_A_jac(int p, double z, double* state, double *f, int col)
{
    bg_quantities &bg = background;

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
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta[p], n_theta, col);
    if(pars.include_pol) add_Liouville_jac_terms(kv, bg.eta, f, index_theta_P[p], n_theta, col);
    
    return;
}

//============================================================================//
// main ODE setup -- B matrix
//============================================================================//
void aniso_system_deltae::def_eval_B(int pi, int po, double z, double* state, double *f, double fac)
{
    // pi == input moment and po == output moment
    bg_quantities &bg = background;
    
    double ftaup   = fac*bg.dtau_deta;
    double vt_b    = state[index_v_b  [pi]  ];
    double Theta1  = state[index_theta[pi]+1];
    double Theta2  = state[index_theta[pi]+2];
    
    // baryon velocity and dipole equation
    f[index_v_b  [po]  ] += 3.0*ftaup/bg.R*(Theta1-vt_b/3.0);
    f[index_theta[po]+1] +=    -ftaup     *(Theta1-vt_b/3.0);

    // photon quadrupole
    f[index_theta[po]+2] += 0.1*ftaup*Theta2;
    
    for(int l=2; l<n_theta; l++)
        f[index_theta[po]+l] += -ftaup*state[index_theta[pi]+l];

    if(pars.include_pol)
    {
        double G0 = state[index_theta_P[pi]+0];
        double G2 = state[index_theta_P[pi]+2];
        
        f[index_theta  [po]+2] += 0.1*ftaup * (       G0+G2);
        f[index_theta_P[po]+0] += 0.5*ftaup * (Theta2+G0+G2);
        f[index_theta_P[po]+2] += 0.1*ftaup * (Theta2+G0+G2);

        for(int l=0; l<n_theta; l++)
            f[index_theta_P[po]+l] += -ftaup*state[index_theta_P[pi]+l];
    }
    
    return;
}

//============================================================================//
// main ODE setup -- B matrix
//============================================================================//
void aniso_system_deltae::def_eval_B_jac(int pi, int po, double z, double* state,
                                         double *f, int col, double fac)
{
    // pi == input moment and po == output moment
    bg_quantities &bg = background;
    
    double ftaup   = fac*bg.dtau_deta;

    // baryon velocity and dipole equation
    if(col == index_v_b[pi])
    {
        f[index_v_b  [po]  ] += -ftaup/bg.R;
        f[index_theta[po]+1] +=  ftaup/3.0;

    }
    else if(col == index_theta[pi]+1)
    {
        f[index_v_b  [po]  ] += 3.0*ftaup/bg.R;
        f[index_theta[po]+1] +=    -ftaup;
    }
    // photon quadrupole
    else if(col == index_theta[pi]+2)
    {
        f[index_theta[po]+2] += 0.1*ftaup;
    }
    
    if(index_theta[pi]+2 <=col && col<index_theta[pi]+n_theta)
        f[index_theta[po]+col-index_theta[pi]] += -ftaup;

    if(pars.include_pol)
    {
        if(col == index_theta[pi]+2)
        {
            f[index_theta_P[po]+0] += 0.5*ftaup;
            f[index_theta_P[po]+2] += 0.1*ftaup;
        }
        else if(col == index_theta_P[pi]+0 || col == index_theta_P[pi]+2)
        {
            f[index_theta  [po]+2] += 0.1*ftaup;
            f[index_theta_P[po]+0] += 0.5*ftaup;
            f[index_theta_P[po]+2] += 0.1*ftaup;
        }

        if(index_theta_P[pi]+0 <=col && col<index_theta_P[pi]+n_theta)
            f[index_theta_P[po]+col-index_theta_P[pi]] += -ftaup;
    }
    
    return;
}

//============================================================================//
// main ODE setup
//============================================================================//
void aniso_system_deltae::def_ODE_full(int, double z, double* state, double *f)
{
    bg_quantities &bg = background;

    //============================================================================//
    // M-term the same for all setups. Should simply add M . X_p to the system
    //============================================================================//
    for(int p=0; p<=n_p+shift; p++) def_eval_A(p, z, state, f);
    for(int p=0; p<=n_p+shift; p++) def_eval_B(p, p, z, state, f);

    //============================================================================//
    // decorrelation and sourcing terms
    //============================================================================//
    if(bg.alpha>0)
    {
        for(int p=1; p<=n_p; p++)               // p==0 term vanishes
            for(int i=0; i<neq_single; i++)     // loop over each moment states at fixed p
                f[index_phi[p+shift]+i]+=-bg.alpha*p                         * state[index_phi[p+shift  ]+i];
        
        for(int p=1; pars.stat_model=="log-normal" && p<=n_p; p++) // p==0 term vanishes
            for(int i=0; i<neq_single; i++)     // loop over each moment states at fixed p
                f[index_phi[p+shift]+i]+=-bg.alpha*p * pow(bg.sigmae, 2)/2.0 * state[index_phi[p+shift-1]+i];

        for(int p=2; p<=n_p; p++)               // p==0 and p=1 terms vanish
            for(int i=0; i<neq_single; i++)     // loop over each moment states at fixed p
                f[index_phi[p+shift]+i]+= bg.alpha*p*(p-1)*pow(bg.sigmae, 2) * state[index_phi[p+shift-2]+i];
//                f[index_phi[p+shift]+i]+= bg.alpha*p*(p-1) * state[index_phi[p+shift-2]+i];
    }

    //============================================================================//
    // B.X_p+1 term
    //============================================================================//
    if(shift==0 && pars.moment_model=="X" && pars.stat_model=="Gaussian")
        for(int p=0; p<=n_p-1; p++) def_eval_B(p+1+shift, p+shift, z, state, f);

    //============================================================================//
    // lambda_{p+1} B.Xbar and B.X_{p+1} term
    //============================================================================//
    if(shift==1 && pars.moment_model=="deltaX" && pars.stat_model=="Gaussian")
    {
        for(int p=0; p<=n_p-1; p++) def_eval_B(p+1+shift, p+shift, z, state, f);
//        for(int p=0; p<=n_p-1; p++) def_eval_B(p+1+shift, p+shift, z, state, f, bg.sigmae);

        // only odd p values contribute
        for(int p=1; bg.alpha>0 && p<=n_p; p+=2)
            def_eval_B(0, p+shift, z, state, f, Lambda[p+1]);
//            def_eval_B(0, p+shift, z, state, f, Lambda[p+1]/pow(bg.sigmae, p));
    }

    //============================================================================//
    // Lambda_p B.Xbar and B.X_{p+m} for m>=1
    //============================================================================//
    if(shift==1 && pars.moment_model=="deltaX" && pars.stat_model=="log-normal")
    {
        for(int m=1; m<=n_p; m++)
            for(int p=0; p<=n_p-m; p++)
                def_eval_B(p+m+shift, p+shift, z, state, f, 1.0/factorial(m));
        
        // only odd p values contribute
        for(int p=1; bg.alpha>0 && p<=n_p; p+=2)
            def_eval_B(0, p+shift, z, state, f, Lambda[p]);
    }

    //============================================================================//
    // perturbative correction treatment
    //============================================================================//
/*    if(n_p==1)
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
*/
    
    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void aniso_system_deltae::def_ODE_jac_simp(int neq, double z, double* state, double *f, int col)
{
    //--------------------------------------------------------------------------
    // This is a slighly wasteful way of getting the jacobian, but since the
    // system is linear, it is less prone to errors.
    //--------------------------------------------------------------------------
    // set required component to unity
    dum_state_vector[col]=1.0;
    
    def_ODE_full(neq, z, &dum_state_vector[0], f);

    // reset to be ready for next evaluation
    dum_state_vector[col]=0.0;

    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void aniso_system_deltae::def_ODE_jac(int neq, double z, double* state, double *f, int col)
{
    bg_quantities &bg = background;

    //============================================================================//
    // find which p value we are using
    //============================================================================//
    int pi;
    for(pi=0; pi<=n_p+shift-1; pi++)
        if(index_phi[pi]<=col && col<index_phi[pi+1]) break;
 
    int p=pi-shift, i=col-index_phi[pi];
    
    //============================================================================//
    // M-term the same for all setups. Should simply add M . X_p to the system
    //============================================================================//
    def_eval_A_jac(pi, z, state, f, col);
    def_eval_B_jac(pi, pi, z, state, f, col);

    //============================================================================//
    // decorrelation and sourcing terms
    //============================================================================//
    if(bg.alpha>0)
    {
        if(1<=p && p<=n_p)
            f[index_phi[pi+0]+i]+=-bg.alpha*p;
        
        if(pars.stat_model=="log-normal" && 0<=p && p<=n_p-1)
            f[index_phi[pi+1]+i]+=-bg.alpha * (p+1) * pow(bg.sigmae, 2)/2.0;
        
        if(0<=p && p<=n_p-2)
            f[index_phi[pi+2]+i]+= bg.alpha*(p+2)*(p+1)*pow(bg.sigmae, 2);
//            f[index_phi[pi+2]+i]+= bg.alpha*(p+2)*(p+1);
    }

    //============================================================================//
    // B.X_p+1 term
    //============================================================================//
    if(shift==0 && pars.moment_model=="X" && pars.stat_model=="Gaussian")
        if(1<=p && p<=n_p) def_eval_B_jac(pi, p+shift-1, z, state, f, col);

    //============================================================================//
    // lambda_{p+1} B.Xbar and B.X_{p+1} term
    //============================================================================//
    if(shift==1 && pars.moment_model=="deltaX" && pars.stat_model=="Gaussian")
    {
        if(1<=p && p<=n_p) def_eval_B_jac(pi, p+shift-1, z, state, f, col);
//        if(1<=p && p<=n_p) def_eval_B_jac(pi, p+shift-1, z, state, f, col, bg.sigmae);

        // only odd p values contribute
        for(int ps=1; pi==0 && bg.alpha>0 && ps<=n_p; ps+=2)
            def_eval_B_jac(0, ps+shift, z, state, f, col, Lambda[ps+1]);
//            def_eval_B_jac(0, ps+shift, z, state, f, col, Lambda[ps+1]/pow(bg.sigmae, ps));
    }

    //============================================================================//
    // Lambda_p B.Xbar and B.X_{p+m} for m>=1
    //============================================================================//
    if(shift==1 && pars.moment_model=="deltaX" && pars.stat_model=="log-normal")
    {
        for(int m=1; m<=n_p; m++)
            for(int p=0; p<=n_p-m; p++)
                if(pi==p+m+shift)
                    def_eval_B_jac(p+m+shift, p+shift, z, state, f, col, 1.0/factorial(m));
        
        // only odd p values contribute
        for(int ps=1; pi==0 && bg.alpha>0 && ps<=n_p; ps+=2)
            def_eval_B_jac(0, ps+shift, z, state, f, col, Lambda[ps]);
    }

    return;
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
/*    {   // for testing purposes very useful
        vector<double> fdum(neq, 0.0);
        def_ODE_jac_simp(neq, z, state, &fdum[0], col);
        def_ODE_jac(neq, z, state, f, col);
        
        for(int i=0; i<neq; i++)
            if(fdum[i]!=0 && fabs(f[i]/fdum[i]-1.0)>1.0e-10)
            {
                cout << col << " " << i << " " << fdum[i] << " " << fdum[i]-f[i] << endl;
                wait_f_r();
            }
    }
*/
    for (int i{0}; i<number_eqs; ++i)
        f[i] *= background.deta_dz;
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

    return bg.g_visi*(_state.y[index_theta[0]] + bg.psi + (psi_prime - phi_prime)/bg.dtau_deta);
}

double aniso_system_deltae::get_j_10_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E)
        return 0.0;

    return background.g_visi*_state.y[index_v_b[0]];
}

double aniso_system_deltae::get_j_20_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E)
        return 0.0;

    // This is correct: 1/10*(T2+G0+G2) is the term that gives --> 1/2*(T2+G0+G2)
    return background.g_visi*(_state.y[index_theta[0]+2]+_state.y[index_theta_P[0]]+_state.y[index_theta_P[0]+2])/2.0;
}

double aniso_system_deltae::get_j_22_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_22_source", "Did not recognise variable request");

    if (req == E) // TODO: is coefficient correct?
        return background.g_visi*pow(6.0, 0.5)*( _state.y[index_theta  [0]+2]
                                                +_state.y[index_theta_P[0]+0]
                                                +_state.y[index_theta_P[0]+2])/2.0;

    return 0.0;
}

//============================================================================//
// setup some return of redshift info from solver
//============================================================================//
vector<string> aniso_system_deltae::get_redshift_info_header()
{
    vector<string> dum;
    dum.push_back("z");
    dum.push_back("a=1/(1+z)");
    dum.push_back("zeta_e");
    dum.push_back("tau_c");
    dum.push_back("sigma_e");
    dum.push_back("r_s [Mpc]");
    dum.push_back("Deta_c [Mpc]");
    dum.push_back("r_s/Deta_c");

    return dum;
}

vector<double> aniso_system_deltae::get_redshift_info()
{
    vector<double> dum;
    
    bg_quantities bg=background;
    
    dum.push_back(bg.zv);
    dum.push_back(1.0/(1.0+bg.zv));
    dum.push_back(bg.zetae);
    dum.push_back(bg.tauc);
    dum.push_back(bg.sigmae);
    dum.push_back(cosm->r_s(bg.zv)/const_Mpc);
    dum.push_back((bg.alpha==0 ? 0 : 1.0/bg.alpha));
    dum.push_back(cosm->r_s(bg.zv)*bg.alpha);

    return dum;
}

//============================================================================//
//============================================================================//
