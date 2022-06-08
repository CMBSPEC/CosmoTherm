//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include "freq_hierarchy.hpp"

//============================================================================//
// yn setups
//============================================================================//
void y0_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0] : (col == 0) ? 1.0  : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = -4.0*y;
    f[1] = FH_constants::gamma_rho*16.0*y - FH_constants::gamma_N*xc*mu;
    f[2] = FH_constants::gamma_T*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;


    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

yn_system::yn_system(Cosmos* cosm_ptr, int n_in):
FH_ODE_def{n_in+3}, cosm{cosm_ptr}, heating{new No_heating{}}, n_max{n_in}
{
    num_jac = 0;
    mixing_matrix = FH_read_matrix("frequency_hierarchy_module/Mk_tables/System_y" + to_string(n_max) + ".dat");
}

vector<string> yn_system::get_state_header() const
{
    vector<string> rval{"z", "y"};
    for (int i{0}; i<n_max; ++i)
        rval.push_back("y" + to_string(i));
    rval.push_back("mu");
    rval.push_back("theta");
    return rval;
}

yn_system::yn_system(Cosmos* cosm_ptr, int n_in, Heating_function* heater):
FH_ODE_def{n_in+3}, cosm{cosm_ptr}, heating{heater}, n_max{n_in}
{
    num_jac = 0;
    mixing_matrix = FH_read_matrix("frequency_hierarchy_module/Mk_tables/System_y" + to_string(n_max) + ".dat");
}

void yn_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };
    vector<double> eval_vec(number_eqs-1);
    for (int i{0}; i<number_eqs-1; ++i)
        eval_vec[i] = (col < 0) ? state[i]  : (col == i) ? 1.0  : 0.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] = 1.0e-300;

    // dYi/dt = KYi = sum MIX_ij Yj
    for (size_t i{0}; i<mixing_matrix.size(); ++i)
    {
        for (size_t j{0}; j<mixing_matrix[i].size(); ++j)
            f[i] += mixing_matrix[i][j] * eval_vec[j];
    }

    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*eval_vec[number_eqs-2];
    f[number_eqs-1] += FH_constants::gamma_T*xc*eval_vec[number_eqs-2];

    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;

}

//============================================================================//
// SD aniso setups
//============================================================================//
mu_limit_system::mu_limit_system(Cosmos* cosm_ptr, double k_in, int n_nu_in, int n_th_in, int n_mu_in):
FH_ODE_def{}, cosm{cosm_ptr}, k_Mpc{k_in}, kv{k_in/const_Mpc},
n_neutrino{max(n_nu_in, 4)}, n_theta{max(n_th_in, 4)}, n_mu{max(n_mu_in, 4)}
{
    eta_spl = new gsl_interp_1d{1.0e-2, 1.0e15, 2500, [&](double z){return cosm->eta(z);}};
    set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::initialise();

    num_jac = 0;
}

void mu_limit_system::set_indices()
{
    index_phi = 0;
    index_delta_dm = 1;
    index_v_dm = 2;
    index_delta_b = 3;
    index_v_b = 4;
    index_neutrino = 5;
    index_theta = index_neutrino + n_neutrino;
    index_mu = index_theta + n_theta;
    index_theta_bg = index_mu + n_mu;
    index_mu_bg = index_theta_bg + 1;


    FH_ODE_def::set_neq(5 + n_neutrino + n_theta + n_mu + 2);
}

void mu_limit_system::set_adiabatic(double z)
{
    // Ma & Bertschinger -> C = 0.5
    double ktau = kv*eta_spl->evaluate(z);
    double R_Nu = cosm->R_Nu(z);
    double psi = 10.0/(15.0+4.0*R_Nu);
    double delta_g = -2.0*psi;
    double theta_c = 1.0/2.0*ktau*psi;
    double A_zeta = 1.0;

    for (int i{0}; i<number_eqs; ++i)
        _state.y[i] = 0.0;

    // phi
    _state.y[index_phi] = -(1.0+2.0/5.0*R_Nu)*psi*A_zeta;
    // delta_dm
    _state.y[index_delta_dm] = 3.0/4.0*delta_g*A_zeta;
    // v_dm
    _state.y[index_v_dm] = theta_c*A_zeta;
    // delta_b
    _state.y[index_delta_b] = 3.0/4.0*delta_g*A_zeta;
    // v_b
    _state.y[index_v_b] = theta_c*A_zeta;

    // neutrino_0
    _state.y[index_neutrino+0] += delta_g/4.0*A_zeta;
    // neutrino_1
    _state.y[index_neutrino+1] += theta_c/3.0*A_zeta;
    // neutrino_2
    _state.y[index_neutrino+2] += ktau*theta_c/15.0*A_zeta;

    // theta_0
    _state.y[index_theta+0] = delta_g/4.0*A_zeta;
    // theta_1
    _state.y[index_theta+1] = theta_c/3.0*A_zeta;
}

vector<string> mu_limit_system::get_state_header() const
{
    vector<string> rval{"z", "phi", "delta_dm", "v_dm", "delta_b", "v_b"};

    for (int ell{0}; ell<n_neutrino; ++ell)
        rval.push_back( "neutrino_" + to_string(ell) );

    for (int ell{0}; ell<n_theta; ++ell)
        rval.push_back( "theta_" + to_string(ell) );

    for (int ell{0}; ell<n_mu; ++ell)
        rval.push_back( "mu_" + to_string(ell) );

    rval.push_back("theta_bg");
    rval.push_back("mu_bg");

    return rval;
}

void mu_limit_system::algebraic_update(double z, double* state)
{
    if(background.zv == z)
        return;

    background.zv = z;
    background.Hz = cosm->H(z);
    background.a = 1.0/(1.0+z);
    background.Hc = background.a*background.Hz/const_cl;
    background.kappa = FOURPI*const_G*pow(background.a/const_cl, 2.0);
    background.R = cosm->R_bg(z);
    background.dtau_deta = -cosm->dtau_deta(z);
    background.sig_s2 = pow(cosm->c_sb(z), 2.0);
    background.eta = eta_spl->evaluate(z);
    background.deta_dz = cosm->deta_dz(z);
    background.dysc_deta = cosm->dtau_deta(z)*cosm->ThetaCMB(z);

    background.rho_dm = cosm->rho_dm(z);
    background.rho_b = cosm->rho_baryon(z);
    background.rho_g = cosm->rho_gamma(z);
    background.rho_Nu = cosm->rho_Nu(z);

    background.TCMB = cosm->TCMB(z);
    background.NH = cosm->NH(z);

    double phi      = state[index_phi];
    double delta_dm = state[index_delta_dm];
    double delta_b  = state[index_delta_b];
    double neut_0   = state[index_neutrino+0];
    double neut_2   = state[index_neutrino+2];
    double theta_0  = state[index_theta+0];
    double theta_2  = state[index_theta+2];

    background.del_rho_m0 = background.rho_dm*delta_dm + background.rho_b*delta_b;
    background.del_rho_r0 = background.rho_g*theta_0 + background.rho_Nu*neut_0;
    background.del_rho_r2 = background.rho_g*theta_2 + background.rho_Nu*neut_2;

    background.psi = -8.0*background.kappa/kv/kv*background.del_rho_r2 - phi;
    background.xc = get_x_crit(z, cosm->ThetaCMB(z));
}

void mu_limit_system::def_ODE(int neq, double z, double* state, double *f, int col)
{
    algebraic_update(z, state);

    for (int i{0}; i<number_eqs; ++i)
        f[i] = 0.0;

    if (col < 0 || num_jac == 1)
    {
        def_ODE_full(neq, z, state, f, col);
    } else {
        def_ODE_jac(neq, z, state, f, col);
    }

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= background.deta_dz;
}

void mu_limit_system::def_ODE_full(int, double z, double* state, double *f, int col)
{
    double Phi = state[index_phi];
    //double delta_dm = state[index_delta_dm];
    double vt_dm = state[index_v_dm];
    double delta_b = state[index_delta_b];
    double vt_b = state[index_v_b];

    double Nu0 = state[index_neutrino+0];
    double Nu1 = state[index_neutrino+1];
    double Nu2 = state[index_neutrino+2];

    double Theta0 = state[index_theta+0];
    double Theta1 = state[index_theta+1];
    double Theta2 = state[index_theta+2];

    double mu_0 = state[index_mu+0];
    double mu_1 = state[index_mu+1];
    double mu_2 = state[index_mu+2];

    double mu_bg = state[index_mu_bg];

    f[index_phi] = background.kappa*(background.del_rho_m0+4.0*background.del_rho_r0)-kv*kv*Phi;
    f[index_phi] /= 3.0*background.Hc;
    f[index_phi] += background.Hc*background.psi;

    f[index_delta_dm] = -3.0*f[index_phi] - kv*vt_dm;
    f[index_v_dm] = kv*background.psi-background.Hc*vt_dm;

    f[index_delta_b] = -3.0*f[index_phi] - kv*vt_b;
    f[index_v_b] = kv*background.psi-background.Hc*vt_b+kv*background.sig_s2*delta_b+background.dtau_deta/background.R*(vt_b-3.0*Theta1);

    f[index_neutrino+0] = -f[index_phi] - kv*Nu1;
    f[index_neutrino+1] = kv*(background.psi+Nu0-2.0*Nu2)/3.0;

    int l;
    for(l=2; l<n_neutrino-1; l++)
        f[index_neutrino+l] = kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*state[index_neutrino+l+1]);

    double Nulmaxp1 = (2.0*l+1.0)/kv/background.eta*state[index_neutrino+l]-state[index_neutrino+l-1];
    f[index_neutrino+l] = kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*Nulmaxp1);

    f[index_theta+0] = -f[index_phi] - kv*Theta1;
    f[index_theta+0] -= FH_constants::gamma_T*background.xc*(mu_0 + (delta_b + Theta0/2.0)*mu_bg)*background.dysc_deta;

    f[index_theta+1] = kv*(background.psi+Theta0-2.0*Theta2)/3.0+background.dtau_deta*(Theta1-vt_b/3.0);
    f[index_theta+2] = 0.4*kv*(Theta1-1.5*state[index_theta+3]) + 0.9*background.dtau_deta*Theta2;

    for(l=3; l<n_theta-1; l++)
    {
        f[index_theta+l] = kv/(2.0+1.0/l)*(state[index_theta+l-1]-(1.0+1.0/l)*state[index_theta+l+1]);
        f[index_theta+l] += background.dtau_deta*state[index_theta+l];
    }

    f[index_theta+l] = kv*state[index_theta+l-1]-( (1.0+l)/background.eta-background.dtau_deta )*state[index_theta+l];

    // mu_0
    f[index_mu+0] += FH_constants::gamma_N*background.xc*(mu_0 + (delta_b + Theta0/2.0)*mu_bg)*background.dysc_deta;
    f[index_mu+0] -= kv*mu_1 - 4.0*mu_bg*f[index_phi];
    // mu_1
    f[index_mu+1] = kv/3.0*mu_0 - 2.0/3.0*kv*mu_2 + 4.0*mu_bg*kv/3.0*background.psi + background.dtau_deta*(mu_1 - 4.0*mu_bg*vt_b/3.0);
    // mu_2
    f[index_mu+2] = 2.0/5.0*kv*mu_1 - 3.0/5.0*kv*state[index_mu+3] + 9.0/10.0*background.dtau_deta*mu_2;
    // mu_ell
    for (l=3; l<n_mu-1; l++)
    {
        f[index_mu+l] = kv/(2.0 + 1.0/l)*(state[index_mu+l-1]-(1.0+1.0/l)*state[index_mu+l+1]);
        f[index_mu+l] += background.dtau_deta*state[index_mu+l];
    }
    //f[index_mu+l] = kv/(2.0 + 1.0/l)*state[index_mu+l-1] + background.dtau_deta*state[index_mu+l];
    f[index_mu+l] = kv*state[index_mu+l-1]-( (1.0+l)/background.eta - background.dtau_deta )*state[index_mu+l];

    // theta_bg
    f[index_theta_bg] = FH_constants::gamma_T*background.dysc_deta*background.xc*mu_bg;
    // mu_bg
    f[index_mu_bg] = -FH_constants::gamma_N*background.dysc_deta*background.xc*mu_bg + FH_constants::gamma_rho*16.0*heater->eval(z)/4.0/(-background.deta_dz);

    return;
}

void mu_limit_system::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    //throw_error("mu_limit_system::def_ODE_jac", "This function isn't yet working!", 1);
    double mu_bg    = state[index_mu_bg];
    double phi      = state[index_phi];
    double delta_b  = state[index_delta_b];
    double v_b      = state[index_v_b];
    double theta_0  = state[index_theta+0];

    if(col==index_phi)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=-kv*kv;
        f[index_phi]/=3.0*background.Hc;
        f[index_phi]+=-background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];
        f[index_v_dm]=-kv;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=-kv;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=-kv/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=-kv/3.0;

        // d mu_0 / d phi
        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
        // d mu_1 / d phi
        f[index_mu+1] = -4.0*mu_bg*kv/3.0;
    }
    else if(col==index_delta_dm)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*background.rho_dm;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];

        // d mu_0 / d delta_dm
        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
    }
    else if(col==index_v_dm)
    {
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-kv;
        f[index_v_dm]=-background.Hc;
    }
    else if(col==index_delta_b)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*background.rho_b;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=kv*background.sig_s2;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];

        f[index_mu+0] = -4.0*mu_bg*f[index_phi] + background.dysc_deta*FH_constants::gamma_N*background.xc*mu_bg;
    }
    else if(col==index_v_b)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b] = -kv;
        f[index_v_b] = -background.Hc+background.dtau_deta/background.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+1] = -background.dtau_deta/3.0;

        // d mu_1 / d v_b
        f[index_mu+1] = -4.0*mu_bg*background.dtau_deta/3.0;
    }
    else if(col==index_neutrino+0)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*4.0*background.rho_Nu;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=kv/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
    }
    else if(col==index_neutrino+1)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-kv;
        f[index_neutrino+2]=0.4*kv;
    }
    else if(col==index_neutrino+2)
    {
        double Psi=-8.0*background.kappa/kv/kv*background.rho_Nu;

        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]+=background.Hc*Psi;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];
        f[index_v_dm]=kv*Psi;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=kv*Psi;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=kv*(Psi-2.0)/3.0;

        if(index_neutrino+3<index_theta)
            f[index_neutrino+3] =kv/(2.0+1.0/3.0);

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=kv*Psi/3.0;
    }
    else if(col>index_neutrino+2 && col<index_theta)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        int l=col-index_neutrino-1;
        f[index_neutrino+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_neutrino+1;
        if(index_neutrino+l<index_theta) f[index_neutrino+l]=kv/(2.0+1.0/l);

        if(col+1==index_theta) f[col]=-(1.0+l)/background.eta;
        if(col+2==index_theta) f[col+1]=kv;
    }
    else if(col==index_theta)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*4.0*background.rho_g;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=kv/3.0;

        // d mu_0 / d theta_0
        f[index_mu+0] = -4.0*mu_bg*f[index_phi] + background.dysc_deta*FH_constants::gamma_N*background.xc/2.0*mu_bg;
        // d mu_1 / d theta_0
        f[index_mu+1] = 4.0*mu_bg*kv/3.0;
    }
    else if(col==index_theta+1)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_v_b]=-3.0*background.dtau_deta/background.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-kv;
        f[index_theta+1]=background.dtau_deta;
        f[index_theta+2]=0.4*kv;
    }
    else if(col==index_theta+2)
    {
        double Psi=-8.0*background.kappa/kv/kv*background.rho_g;

        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]+=background.Hc*Psi;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];
        f[index_v_dm]=kv*Psi;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=kv*Psi;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=kv*Psi/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=kv*(Psi-2.0)/3.0;
        f[index_theta+2]=0.9*background.dtau_deta;

        f[index_theta+3] =kv/(2.0+1.0/3.0);

        // d mu_0 / d theta_2
        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
        // d mu_1 / d theta_2
        f[index_mu+1] = 4.0*mu_bg*kv*Psi/3.0;
    }
    else if(col>index_theta+2 && col<index_mu)
    {
        //==========================================================================================
        // Photon moments
        //==========================================================================================
        int l=col-index_theta-1;
        f[index_theta+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_theta;
        f[index_theta+l]+=background.dtau_deta;

        l=col-index_theta+1;
        if(index_theta+l<index_mu) f[index_theta+l] =kv/(2.0+1.0/l);

        if(col+1==index_mu) f[col]=-(1.0+l)/background.eta+background.dtau_deta;
        if(col+2==index_mu) f[col+1]=kv;
    }
    // mu_0
    else if(col == index_mu)
    {
        // d theta_0 / d mu_0
        f[index_theta+0] = -background.dysc_deta*FH_constants::gamma_T*background.xc;
        // d mu_0 / d mu_0
        f[index_mu+0] = background.dysc_deta*FH_constants::gamma_N*background.xc;
        // d mu_1 / d mu_0
        f[index_mu+1] = kv/3.0;
    }
    // mu_1
    else if(col == index_mu+1)
    {
        // d mu_0 / d mu_1
        f[index_mu+0] = -kv;
        // d mu_1 / d mu_1
        f[index_mu+1] = background.dtau_deta;
        // d mu_2 / d mu_1
        f[index_mu+2] = 2.0/5.0*kv;
    }
    // mu_2
    else if(col == index_mu+2)
    {
        // d mu_1 / d mu_2
        f[index_mu+1] = -2.0/3.0*kv;
        // d mu_2 / d mu_2
        f[index_mu+2] = 9.0/10.0*background.dtau_deta;
        // d mu_3 / d mu_2
        f[index_mu+3] = kv/(2.0+1.0/3.0);
    }
    // mu_ell
    else if(col>index_mu+2 && col<index_theta_bg)
    {
        int l = col-index_mu-1;
        f[index_mu+l] = -(1.0+1.0/l)*kv/(2.0+1.0/l);

        l = col-index_mu;
        f[index_mu+l] += background.dtau_deta;

        l = col-index_mu+1;
        if (index_mu+l<index_theta_bg)
            f[index_mu+l] = kv/(2.0+1.0/l);

        if(col+1 == index_theta_bg) f[col] =- (1.0+l)/background.eta+background.dtau_deta;
        if(col+2 == index_theta_bg) f[col+1] = kv;
    }
    else if(col==index_mu_bg)
    {
        double phi_prime = (background.kappa*(background.del_rho_m0+4.0*background.del_rho_r0)-kv*kv*phi)/3.0/background.Hc + background.Hc*background.psi;

        // d theta_bg / d mu_bg
        f[index_theta_bg] = background.dysc_deta*FH_constants::gamma_T*background.xc;
        // d mu_bg / d mu_bg
        f[index_mu_bg] = -background.dysc_deta*FH_constants::gamma_N*background.xc;

        // d theta_0 / d mu_bg
        f[index_theta+0] = - background.dysc_deta*FH_constants::gamma_T*background.xc*(delta_b + theta_0/2.0);
        // d mu_0 / d mu_bg
        f[index_mu+0] = - 4.0*phi_prime + background.dysc_deta*FH_constants::gamma_N*background.xc*(delta_b + theta_0/2.0);
        // d mu_1 / d mu_bg
        f[index_mu+1] = + 4.0*kv/3.0*background.psi - background.dtau_deta*4.0*v_b/3.0;

    }

    return;
}
