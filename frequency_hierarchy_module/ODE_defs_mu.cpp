//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <unordered_map>
#include <algorithm>

#include "freq_hierarchy.hpp"

//============================================================================//
// Mu aniso setup
//============================================================================//
mu_aniso_system::mu_aniso_system(Cosmos* cosm_ptr, double k_in, int n_nu_in, int n_th_in, int n_mu_in):
FH_ODE_def{}, cosm{cosm_ptr}, k_Mpc{k_in}, kv{k_in/const_Mpc},
n_neutrino{max(n_nu_in, 4)}, n_theta{max(n_th_in, 4)}, n_mu{max(n_mu_in, 4)}
{
    eta_spl = new gsl_loglog_interp_1d{1.0e-2, 1.0e15, 2500, [&](double z){return cosm->eta(z);}};
    tcos_spl = new gsl_loglog_interp_1d{1.0e-2, 1.0e15, 2500, [&](double z){return cosm->t(z);}};
    set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::initialise();

    num_jac = 0;
}

void mu_aniso_system::set_indices()
{
    index_map["phi"] = 0;
    index_map["delta_dm"] = 1;
    index_map["v_dm"] = 2;
    index_map["delta_b"] = 3;
    index_map["v_b"] = 4;
    for (int i{0}; i<n_neutrino; ++i)
        index_map["nu_" + to_string(i)] = 5 + i;
    for (int i{0}; i<n_theta; ++i)
        index_map["theta_" + to_string(i)] = 5 + n_neutrino + i;
    for (int i{0}; i<n_mu; ++i)
        index_map["mu_" + to_string(i)] = 5 + n_neutrino + n_theta + i;
    index_map["theta_bg"] = 5 + n_neutrino + n_theta + n_neutrino;
    index_map["mu_bg"] = 5 + n_neutrino + n_theta + n_neutrino + 1;

    index_phi = index_map["phi"];
    index_delta_dm = index_map["delta_dm"];
    index_v_dm = index_map["v_dm"];
    index_delta_b = index_map["delta_b"];
    index_v_b = index_map["v_b"];
    index_neutrino = index_map["nu_0"];
    index_theta = index_map["theta_0"];
    index_mu = index_map["mu_0"];
    index_theta_bg = index_map["theta_bg"];
    index_mu_bg = index_map["mu_bg"];

    FH_ODE_def::set_neq(5 + n_neutrino + n_theta + n_mu + 2);
}

void mu_aniso_system::set_adiabatic(double z)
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

void mu_aniso_system::algebraic_update(double z, double* state)
{
    if(background.zv == z)
        return;

    background.zv = z;
    background.Hz = cosm->H(z);
    background.a = 1.0/(1.0+z);
    background.Hc = background.a*background.Hz/const_cl;
    background.kappa = FOURPI*const_G*pow(background.a/const_cl, 2.0);
    background.R = cosm->R_bg(z);
    background.dtau_deta = cosm->dtau_deta(z);
    background.sig_s2 = pow(cosm->c_sb(z), 2.0);
    background.eta = eta_spl->evaluate(z);
    background.deta_dz = cosm->deta_dz(z);
    background.dysc_deta = background.dtau_deta*cosm->ThetaCMB(z);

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

void mu_aniso_system::def_ODE(int neq, double z, double* state, double *f, int col)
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

void mu_aniso_system::def_ODE_full(int, double z, double* state, double *f, int col)
{
    bg_quantities &bg=background;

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

    f[index_phi] = bg.kappa*(bg.del_rho_m0+4.0*bg.del_rho_r0)-kv*kv*Phi;
    f[index_phi] /= 3.0*bg.Hc;
    f[index_phi] += bg.Hc*bg.psi;

    f[index_delta_dm] = -3.0*f[index_phi] - kv*vt_dm;
    f[index_v_dm] = kv*bg.psi-bg.Hc*vt_dm;

    f[index_delta_b] = -3.0*f[index_phi] - kv*vt_b;
    f[index_v_b] = kv*bg.psi-bg.Hc*vt_b+kv*bg.sig_s2*delta_b-bg.dtau_deta/bg.R*(vt_b-3.0*Theta1);

    f[index_neutrino+0] = -f[index_phi] - kv*Nu1;
    f[index_neutrino+1] = kv*(bg.psi+Nu0-2.0*Nu2)/3.0;

    int l;
    for(l=2; l<n_neutrino-1; l++)
        f[index_neutrino+l] = kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*state[index_neutrino+l+1]);

    double Nulmaxp1 = (2.0*l+1.0)/kv/bg.eta*state[index_neutrino+l]-state[index_neutrino+l-1];
    f[index_neutrino+l] = kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*Nulmaxp1);

    f[index_theta+0] = -f[index_phi] - kv*Theta1;
    f[index_theta+1] = kv*(bg.psi+Theta0-2.0*Theta2)/3.0-bg.dtau_deta*(Theta1-vt_b/3.0);
    f[index_theta+2] = 0.4*kv*(Theta1-1.5*state[index_theta+3]) - 0.9*bg.dtau_deta*Theta2;

    for(l=3; l<n_theta-1; l++)
    {
        f[index_theta+l] = kv/(2.0+1.0/l)*(state[index_theta+l-1]-(1.0+1.0/l)*state[index_theta+l+1]);
        f[index_theta+l] -= bg.dtau_deta*state[index_theta+l];
    }

    f[index_theta+l] = kv*state[index_theta+l-1]-( (1.0+l)/bg.eta+bg.dtau_deta )*state[index_theta+l];

    //==========================================================================================
    // spectral distortion interaction
    //==========================================================================================
    // effects from conversion mu --> Theta
    f[index_theta+0] -= FH_constants::gamma_T*bg.xc*(mu_0 + (delta_b + Theta0/2.0)*mu_bg)*bg.dysc_deta;

    // mu_0
    f[index_mu+0] += FH_constants::gamma_N*bg.xc*(mu_0 + (delta_b + Theta0/2.0)*mu_bg)*bg.dysc_deta;
    f[index_mu+0] += -kv*mu_1 - 4.0*mu_bg*f[index_phi];
    // mu_1
    f[index_mu+1] = kv/3.0*mu_0 - 2.0/3.0*kv*mu_2 + 4.0*mu_bg*kv/3.0*bg.psi
                  - bg.dtau_deta*(mu_1 - 4.0*mu_bg*vt_b/3.0);
    // mu_2
    f[index_mu+2] = 2.0/5.0*kv*mu_1 - 3.0/5.0*kv*state[index_mu+3] - 9.0/10.0*bg.dtau_deta*mu_2;
    // mu_ell
    for (l=3; l<n_mu-1; l++)
    {
        f[index_mu+l]  = kv/(2.0 + 1.0/l)*(state[index_mu+l-1]-(1.0+1.0/l)*state[index_mu+l+1]);
        f[index_mu+l] -= bg.dtau_deta*state[index_mu+l];

    }
    //f[index_mu+l] = kv/(2.0 + 1.0/l)*state[index_mu+l-1] - bg.dtau_deta*state[index_mu+l];
    f[index_mu+l] = kv*state[index_mu+l-1]-( (1.0+l)/bg.eta + bg.dtau_deta )*state[index_mu+l];

    // theta_bg
    f[index_theta_bg] = FH_constants::gamma_T*bg.dysc_deta*bg.xc*mu_bg;
    // mu_bg
    f[index_mu_bg] = -FH_constants::gamma_N*bg.dysc_deta*bg.xc*mu_bg
                     +FH_constants::gamma_rho*heater->eval(bg)/(-bg.deta_dz);

    return;
}

void mu_aniso_system::def_ODE_jac(int, double z, double* state, double *f, int col)
{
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
        f[index_theta+0] += -background.dysc_deta*FH_constants::gamma_T*background.xc*mu_bg;
    }
    else if(col==index_v_b)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b] = -kv;
        f[index_v_b] = -background.Hc-background.dtau_deta/background.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+1] = background.dtau_deta/3.0;

        // d mu_1 / d v_b
        f[index_mu+1] = 4.0*mu_bg*background.dtau_deta/3.0;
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

        f[index_mu+0]=-4.0*mu_bg*f[index_phi];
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

        if(index_neutrino+3<index_neutrino+n_neutrino)
            f[index_neutrino+3] =kv/(2.0+1.0/3.0);

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=kv*Psi/3.0;

        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
        f[index_mu+1] = 4.0*mu_bg*kv*Psi/3.0;
    }
    else if(col>index_neutrino+2 && col<index_neutrino+n_neutrino)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        int l=col-index_neutrino-1;
        f[index_neutrino+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l = col-index_neutrino+1;
        if (index_neutrino + l < index_neutrino + n_neutrino)
        {
            f[index_neutrino+l]=kv/(2.0+1.0/l);
        }

        if(col+1==index_neutrino+n_neutrino)
            f[col]=-(1.0+l)/background.eta;
        if(col+2==index_neutrino+n_neutrino)
            f[col+1]=kv;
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
        f[index_theta+0]=-f[index_phi] - background.dysc_deta*FH_constants::gamma_T*background.xc/2.0*mu_bg;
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
        f[index_v_b]=3.0*background.dtau_deta/background.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-kv;
        f[index_theta+1]=-background.dtau_deta;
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
        f[index_theta+2]=-0.9*background.dtau_deta;

        f[index_theta+3] =kv/(2.0+1.0/3.0);

        // d mu_0 / d theta_2
        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
        // d mu_1 / d theta_2
        f[index_mu+1] = 4.0*mu_bg*kv*Psi/3.0;
    }
    else if(col>index_theta+2 && col<index_theta+n_theta)
    {
        //==========================================================================================
        // Photon moments
        //==========================================================================================
        int l=col-index_theta-1;
        f[index_theta+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_theta;
        f[index_theta+l]-=background.dtau_deta;

        l=col-index_theta+1;
        if(index_theta+l<index_theta+n_theta) f[index_theta+l] =kv/(2.0+1.0/l);

        if(col+1==index_theta+n_theta) f[col]=-(1.0+l)/background.eta-background.dtau_deta;
        if(col+2==index_theta+n_theta) f[col+1]=kv;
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
        f[index_mu+1] = -background.dtau_deta;
        // d mu_2 / d mu_1
        f[index_mu+2] = 2.0/5.0*kv;
    }
    // mu_2
    else if(col == index_mu+2)
    {
        // d mu_1 / d mu_2
        f[index_mu+1] = -2.0/3.0*kv;
        // d mu_2 / d mu_2
        f[index_mu+2] = -9.0/10.0*background.dtau_deta;
        // d mu_3 / d mu_2
        f[index_mu+3] = kv/(2.0+1.0/3.0);
    }
    // mu_ell
    else if(col>index_mu+2 && col<index_mu+n_mu)
    {
        int l = col-index_mu-1;
        f[index_mu+l] = -(1.0+1.0/l)*kv/(2.0+1.0/l);

        l = col-index_mu;
        f[index_mu+l] -= background.dtau_deta;

        l = col-index_mu+1;
        if (index_mu+l<index_mu+n_mu)
            f[index_mu+l] = kv/(2.0+1.0/l);

        if(col+1 == index_mu+n_mu) f[col] =- (1.0+l)/background.eta - background.dtau_deta;
        if(col+2 == index_mu+n_mu) f[col+1] = kv;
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
        f[index_mu+1] = + 4.0*kv/3.0*background.psi + background.dtau_deta*4.0*v_b/3.0;

    }

    return;
}
