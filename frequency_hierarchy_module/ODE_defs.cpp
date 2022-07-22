//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <unordered_map>
#include <algorithm>

#include "freq_hierarchy.hpp"

vector<string> FH_ODE_def::get_state_header()
{
    vector<string> rval{"z"};
    for (const auto& it : index_map )
        rval.push_back( it.first );

    sort(rval.begin(), rval.end(), [&](const string& a, const string& b)
    { return (a=="z") ? true : (b=="z") ? false : index_map[a] < index_map[b]; } );
    
    return rval;
}

//============================================================================//
// yn setups
//============================================================================//
yn_system::yn_system(Cosmos* cosm_ptr, int n_in):
yn_system{cosm_ptr, n_in, new No_heating{}} {}

void yn_system::set_indices()
{
    index_map["y_0_bg"] = 0;
    for (int i{0}; i<number_eqs-2; ++i)
        index_map["y_" + to_string(i) + "_bg"] = i+1;
    index_map["mu_bg"] = number_eqs-2;
    index_map["theta_bg"] = number_eqs-1;

    index_y = index_map["y_0_bg"];
    index_mu = index_map["mu_bg"];
    index_theta = index_map["theta_bg"];
}

yn_system::yn_system(Cosmos* cosm_ptr, int n_in, Heating_function* heater):
FH_ODE_def{n_in+3}, cosm{cosm_ptr}, heating{heater}, n_max{n_in}
{
    num_jac = 0;
    mixing_matrix = FH_read_matrix("frequency_hierarchy_module/matrices/Y" + to_string(n_max) + "/MkF.dat");

    tcos_spl = new gsl_loglog_interp_1d{1.0e-2, 5.0e14, 2500, [&](double z){return cosm->t(z);}};

    set_indices();
}

void yn_system::algebraic_update(double z, double* state)
{
    if(background.zv == z) return;

    background.zv = z;
    background.Hz = cosm->H(z);
    background.tcos = tcos_spl->evaluate(z);
    background.xc = get_x_crit(z, cosm->ThetaCMB(z));
}

void yn_system::def_ODE(int, double z, double* state, double *f, int col)
{
    algebraic_update(z, state);

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    vector<double> eval_vec(number_eqs-1);
    for (int i{0}; i<number_eqs-1; ++i)
        eval_vec[i] = (col < 0) ? state[i]  : (col == i) ? 1.0  : 0.0;

    // dYi/dt = KYi = sum MIX_ij Yj
    for (size_t i{0}; i<mixing_matrix.size(); ++i)
    {
        for (size_t j{0}; j<mixing_matrix[i].size(); ++j)
            f[i] += mixing_matrix[i][j] * eval_vec[j];
    }

    // Photon injection
    f[index_mu   ] -= FH_constants::gamma_N*background.xc*eval_vec[index_mu];
    f[index_theta] += FH_constants::gamma_T*background.xc*eval_vec[index_mu];

    // Heating
    if (col < 0)
        f[index_y] += heating->eval(background)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;

}

//============================================================================//
// yn aniso setup
//============================================================================//
yn_aniso_system::yn_aniso_system(Cosmos* cosm_ptr, double k_in,
                                 int n_nu_in, int n_yn_in,
                                 int n_mu_in, int n_th_in,
                                 int yn_max_in,
                                 bool perturbed_heating,
                                 bool perturbed_therm_em,
                                 bool perturbed_therm_sc):
FH_ODE_def{}, cosm{cosm_ptr}, k_Mpc{k_in}, kv{k_in/const_Mpc},
yn_max{yn_max_in}, n_neutrino{max(n_nu_in, 4)},
n_yn{max(n_yn_in, 4)}, n_mu{max(n_yn_in, 4)}, n_theta{max(n_th_in, 4)},
perturbed_heating{perturbed_heating} // TODO mu ell?
{
    eta_spl = new gsl_loglog_interp_1d{1.0e-2, 1.0e15, 2500, [&](double z){return cosm->eta(z);}};
    tcos_spl = new gsl_loglog_interp_1d{1.0e-2, 5.0e14, 2500, [&](double z){return cosm->t(z);}};
    set_indices();

    homogeneous_matrix = FH_read_matrix("frequency_hierarchy_module/matrices/Y" + to_string(yn_max) + "/MkF.dat");
    komp_matrix = FH_read_matrix("frequency_hierarchy_module/matrices/Y" + to_string(yn_max) + "/KF.dat");
    boost_matrix = FH_read_matrix("frequency_hierarchy_module/matrices/Y" + to_string(yn_max) + "/OF.dat");

    // TODO Temp fix
    homogeneous_matrix = transpose_matrix(homogeneous_matrix);
    homogeneous_matrix.push_back(vector<double>(homogeneous_matrix[0].size()));
    homogeneous_matrix = transpose_matrix(homogeneous_matrix);

    komp_matrix = transpose_matrix(komp_matrix);
    boost_matrix = transpose_matrix(boost_matrix);

    // Initialise the ODE_def parent class
    FH_ODE_def::initialise();

    num_jac = 0;

    p_em=(perturbed_therm_em ? 1.0 : 0.0);
    p_sc=(perturbed_therm_sc ? 1.0 : 0.0);

    Doppler=1.0;
    Potential=1.0;
}

void yn_aniso_system::set_indices()
{
    index_map["phi"] = 0;
    index_map["delta_dm"] = 1;
    index_map["v_dm"] = 2;
    index_map["delta_b"] = 3;
    index_map["v_b"] = 4;
    for (int i{0}; i<n_neutrino; ++i)
        index_map["nu_" + to_string(i)] = 5 + i;

    for (int n{0}; n<yn_max+1; ++n)
    {
        for (int ell{0}; ell<n_yn; ++ell)
            index_map["y_" + to_string(n) + "_" + to_string(ell)] = 5 + n_neutrino + n*n_yn + ell;
    }

    for (int i{0}; i<n_mu; ++i)
        index_map["mu_" + to_string(i)] = 5 + n_neutrino + (yn_max+1)*n_yn + i;

    for (int i{0}; i<n_theta; ++i)
        index_map["theta_" + to_string(i)] = 5 + n_neutrino + (yn_max+1)*n_yn + n_mu + i;

    for (int n{0}; n<yn_max+1; ++n)
        index_map["y_" + to_string(n) + "_bg"] = 5 + n_neutrino + (yn_max+1)*n_yn + n_mu + n_theta + n;

    index_map["mu_bg"] = 5 + n_neutrino + (yn_max+1)*n_yn + n_mu + n_theta + (yn_max+1);
    index_map["theta_bg"] = 5 + n_neutrino + (yn_max+1)*n_yn + n_mu + n_theta + (yn_max+1) + 1;

    index_phi = index_map["phi"];
    index_delta_dm = index_map["delta_dm"];
    index_v_dm = index_map["v_dm"];
    index_delta_b = index_map["delta_b"];
    index_v_b = index_map["v_b"];
    index_neutrino = index_map["nu_0"];
    index_y = index_map["y_0_0"];
    index_mu = index_map["mu_0"];
    index_theta = index_map["theta_0"];
    index_y_bg = index_map["y_0_bg"];
    index_mu_bg = index_map["mu_bg"];
    index_theta_bg = index_map["theta_bg"];

    FH_ODE_def::set_neq(index_theta_bg+1);
}

void yn_aniso_system::set_adiabatic(double z)
{
    // Ma & Bertschinger -> C = 0.5
    double ktau = kv*eta_spl->evaluate(z);
    double R_Nu = cosm->R_Nu(z);
    double A_zeta = 1.0;

    double psi = 10.0/(15.0+4.0*R_Nu)*A_zeta;
    double delta_g = -2.0*psi;
    double theta_c = 1.0/2.0*ktau*psi;

    for (int i{0}; i<number_eqs; ++i) _state.y[i] = 0.0;

    // phi
    _state.y[index_phi] = -(1.0+2.0/5.0*R_Nu)*psi;
    // delta_dm
    _state.y[index_delta_dm] = 3.0/4.0*delta_g;
    // v_dm
    _state.y[index_v_dm] = theta_c;
    // delta_b
    _state.y[index_delta_b] = 3.0/4.0*delta_g;
    // v_b
    _state.y[index_v_b] = theta_c;

    // neutrino_0
    _state.y[index_neutrino+0] += delta_g/4.0;
    // neutrino_1
    _state.y[index_neutrino+1] += theta_c/3.0;
    // neutrino_2
    _state.y[index_neutrino+2] += ktau*theta_c/15.0;

    // theta_0
    _state.y[index_theta+0] = delta_g/4.0;
    // theta_1
    _state.y[index_theta+1] = theta_c/3.0;
}

void yn_aniso_system::algebraic_update(double z, double* state)
{
    if(background.zv == z) return;

    background.zv = z;
    background.Hz = cosm->H(z);
    background.a = 1.0/(1.0+z);
    background.tcos = tcos_spl->evaluate(z);
    background.Hc = background.a*background.Hz/const_cl;
    background.kappa = FOURPI*const_G*pow(background.a/const_cl, 2.0);
    background.R = cosm->R_bg(z);
    background.sig_s2 = pow(cosm->c_sb(z), 2.0);
    background.eta = eta_spl->evaluate(z);
    background.deta_dz = cosm->deta_dz(z);
    background.dtau_deta = cosm->dtau_deta(z);
    background.dysc_deta = background.dtau_deta*cosm->ThetaCMB(z);

    background.rho_dm = cosm->rho_dm(z);
    background.rho_b  = cosm->rho_baryon(z);
    background.rho_g  = cosm->rho_gamma(z);
    background.rho_Nu = cosm->rho_Nu(z);

    background.TCMB = cosm->TCMB(z);
    background.NH   = cosm->NH(z);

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

void yn_aniso_system::def_ODE(int neq, double z, double* state, double *f, int col)
{
    algebraic_update(z, state);

    for (int i{0}; i<number_eqs; ++i)
        f[i] = 0.0;

    if (col < 0 || num_jac == 1)
        def_ODE_full(neq, z, state, f, col);
    else
        def_ODE_jac(neq, z, state, f, col);

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= background.deta_dz;
}

void yn_aniso_system::def_ODE_full(int, double z, double* state, double *f, int col)
{
    bg_quantities &bg=background;

    double Phi = state[index_phi];
    double delta_dm = state[index_delta_dm];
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

    double mu_bg = state[index_mu_bg];
    double theta_bg = state[index_theta_bg];

    vector<double> SD_bg_monopole(yn_max+2);    // JC: allocating memory takes extra time...
    vector<double> SD_pert_monopole(yn_max+2);

    for (int n{0}; n<yn_max+2; ++n)
    {
        SD_bg_monopole[n] = state[index_y_bg + n];
        SD_pert_monopole[n] = state[index_y + n*n_yn];
    }

    vector<double> Mb_y00 = M_dot_V(boost_matrix, SD_bg_monopole);
    vector<double> Mk_y00 = M_dot_V(homogeneous_matrix, SD_bg_monopole);
    vector<double> Mk_y10 = M_dot_V(homogeneous_matrix, SD_pert_monopole);

    // JC: doing '+=' even for first call seems dangerous...
    f[index_phi] += bg.kappa*(bg.del_rho_m0+4.0*bg.del_rho_r0)-kv*kv*Phi;
    f[index_phi] /= 3.0*bg.Hc;
    f[index_phi] += bg.Hc*bg.psi;

    f[index_delta_dm] += -3.0*f[index_phi] - kv*vt_dm;
    f[index_v_dm] += kv*bg.psi-bg.Hc*vt_dm;

    f[index_delta_b] += -3.0*f[index_phi] - kv*vt_b;
    f[index_v_b ] += kv*bg.psi-bg.Hc*vt_b+kv*bg.sig_s2*delta_b+bg.dtau_deta/bg.R*(3.0*Theta1-vt_b);

    f[index_neutrino+0] += -f[index_phi] - kv*Nu1;
    f[index_neutrino+1] += kv*(bg.psi+Nu0-2.0*Nu2)/3.0;

    int l;
    for(l=2; l<n_neutrino-1; l++)
        f[index_neutrino+l] += kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*state[index_neutrino+l+1]);

    double Nulmaxp1 = (2.0*l+1.0)/kv/bg.eta*state[index_neutrino+l]-state[index_neutrino+l-1];
    f[index_neutrino+l] += kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*Nulmaxp1);

    // Regular propagation effects
    f[index_theta+0] += -f[index_phi] - kv*Theta1;
    f[index_theta+1] += kv*(bg.psi+Theta0-2.0*Theta2)/3.0-bg.dtau_deta*(Theta1-vt_b/3.0);
    f[index_theta+2] += 0.4*kv*(Theta1-1.5*state[index_theta+3]) - 0.9*bg.dtau_deta*Theta2;

    for(l=3; l<n_theta-1; l++)
    {
        f[index_theta+l] += kv/(2.0+1.0/l)*(state[index_theta+l-1]-(1.0+1.0/l)*state[index_theta+l+1]);
        f[index_theta+l] -= bg.dtau_deta*state[index_theta+l];
    }

    f[index_theta+l] += kv*state[index_theta+l-1]-( (1.0+l)/bg.eta+bg.dtau_deta )*state[index_theta+l];

    //===========================================================================
    // SD equations
    //===========================================================================
    // inhomogeneous part
    //---------------------------------------------------------------------------
    for (int index{0}; index<yn_max+2; ++index)
    {
        int SD_index = index_y + index*n_yn;

        // Regular propagation
        f[SD_index+0] += -kv*state[SD_index+1];
        f[SD_index+1] += 1.0/3.0*kv*state[SD_index+0] - 2.0/3.0*kv*state[SD_index+2];
        f[SD_index+2] += 2.0/5.0*kv*state[SD_index+1] - 3.0/5.0*kv*state[SD_index+3];

        // Thompson terms
        f[SD_index+1] -=          bg.dtau_deta*state[SD_index+1];
        f[SD_index+2] -= 9.0/10.0*bg.dtau_deta*state[SD_index+2];

        // Higher multipoles
        for (l=3; l<n_yn-1; ++l)
        {
            f[SD_index+l] += kv/(2.0 + 1.0/l)*(state[SD_index+l-1]-(1.0+1.0/l)*state[SD_index+l+1]);
            f[SD_index+l] -= bg.dtau_deta*state[SD_index+l];
        }

        // Safe truncation of hierarchy
        f[SD_index+l] += kv*state[SD_index+l-1]-( (1.0+l)/bg.eta + bg.dtau_deta )*state[SD_index+l];

        // Komp matrices
        f[SD_index+0] += bg.dysc_deta*Mk_y10[index];
        f[SD_index+0] += bg.dysc_deta*p_sc*delta_b*Mk_y00[index];

        // Boost matrix + Potentials
        f[SD_index+0] += -Potential*Mb_y00[index]*f[index_phi];
        f[SD_index+1] +=  Potential*Mb_y00[index]*kv*bg.psi/3.0;

        // Boost matrix + velocity
        f[SD_index+1] +=  Doppler*bg.dtau_deta*Mb_y00[index]*vt_b/3.0;
    }

    // Effects of D^(0) + D^(1) (photon injection, BR and DC physics)
    f[index_mu   +0] -= bg.dysc_deta*FH_constants::gamma_N*bg.xc*(mu_0 + p_em*(delta_b + Theta0/2.0)*mu_bg);
    f[index_theta+0] += bg.dysc_deta*FH_constants::gamma_T*bg.xc*(mu_0 + p_em*(delta_b + Theta0/2.0)*mu_bg);

    // Boosting theta_bg
    f[index_theta+0] += -3.0*theta_bg* Potential*f[index_phi];
    f[index_y    +0] += -    theta_bg* Potential*f[index_phi];

    f[index_theta+1] +=  3.0*theta_bg*(Potential*kv*bg.psi + Doppler*bg.dtau_deta*vt_b)/3.0;
    f[index_y    +1] +=      theta_bg*(Potential*kv*bg.psi + Doppler*bg.dtau_deta*vt_b)/3.0;

    // important correction to velocity equation to balance corresponding source
    f[index_v_b] += bg.dtau_deta/bg.R*(3.0*0.0-vt_b*4.0*theta_bg);

    //---------------------------------------------------------------------------
    // Homogeneous part
    //---------------------------------------------------------------------------
    // Kompaneets terms for yn
    for (int i{0}; i<yn_max+2; ++i) f[index_y_bg+i] += bg.dysc_deta*Mk_y00[i];

    // Heating
    f[index_y_bg] += heater->eval(bg)/(-bg.deta_dz)/4.0;

    if(perturbed_heating)
        f[index_y+0] += heater->eval_pert(bg, delta_dm+bg.psi)/(-bg.deta_dz)/4.0;

    // Background D^(0) vector (photon injection, BR and DC physics)
    f[index_mu_bg   ] -= bg.dysc_deta*FH_constants::gamma_N*bg.xc*mu_bg;
    f[index_theta_bg] += bg.dysc_deta*FH_constants::gamma_T*bg.xc*mu_bg;

    return;
}

void yn_aniso_system::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    double mu_bg    = state[index_mu_bg];
    double theta_bg = state[index_theta_bg];
    double phi      = state[index_phi];
    double delta_b  = state[index_delta_b];
    double v_b      = state[index_v_b];
    double theta_0  = state[index_theta+0];

    // TODO restrict the generation of this to when it is strictly necessary
    vector<double> SD_bg_monopole(yn_max+2);
    vector<double> SD_pert_monopole(yn_max+2);
    vector<double> SD_bg_monopole_PDE(yn_max+2);
    vector<double> SD_pert_monopole_PDE(yn_max+2);

    for (int n{0}; n<yn_max+2; ++n)
    {
        SD_bg_monopole[n] = state[index_y_bg + n];
        SD_pert_monopole[n] = state[index_y + n*n_yn];
        SD_bg_monopole_PDE[n] = (col < 0) ? state[index_y_bg + n]  : (col == index_y_bg + n) ? 1.0  : 0.0;
        SD_pert_monopole_PDE[n] = (col < 0) ? state[index_y + n*n_yn]  : (col == index_y + n*n_yn) ? 1.0  : 0.0;
    }

    vector<double> Mb_y00 = M_dot_V(boost_matrix, SD_bg_monopole);
    vector<double> Mk_y00 = M_dot_V(homogeneous_matrix, SD_bg_monopole);
    vector<double> Mk_y10 = M_dot_V(homogeneous_matrix, SD_pert_monopole);
    vector<double> Mb_y00_PDE = M_dot_V(boost_matrix, SD_bg_monopole_PDE);
    vector<double> Mk_y00_PDE = M_dot_V(homogeneous_matrix, SD_bg_monopole_PDE);
    vector<double> Mk_y10_PDE = M_dot_V(homogeneous_matrix, SD_pert_monopole_PDE);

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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;

            f[SD_index+0] = -Potential*Mb_y00[index]*f[index_phi];
            f[SD_index+1] = -Potential*Mb_y00[index]*kv/3.0;
        }

        // Boosting theta_bg
        f[index_theta+0] += -3.0*theta_bg*Potential*f[index_phi];
        f[index_y    +0] += -    theta_bg*Potential*f[index_phi];

        f[index_theta+1] +=  3.0*theta_bg*Potential*kv/3.0;
        f[index_y    +1] +=      theta_bg*Potential*kv/3.0;

        // Heating
        if(perturbed_heating)
            f[index_y+0] += heater->eval_pert(background, -1.0)/(-background.deta_dz)/4.0;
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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            f[SD_index+0] = -Potential*Mb_y00[index]*f[index_phi];
        }
        // Boosting theta_bg
        f[index_theta+0] += -3.0*theta_bg*Potential*f[index_phi];
        f[index_y    +0] += -    theta_bg*Potential*f[index_phi];

        // Heating
        if(perturbed_heating)
            f[index_y+0] += heater->eval_pert(background, 1.0)/(-background.deta_dz)/4.0;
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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            f[SD_index+0] += -Potential*Mb_y00[index]*f[index_phi];
            f[SD_index+0] += background.dysc_deta*p_sc*Mk_y00[index];
        }
        // Boosting theta_bg
        f[index_theta+0] += -3.0*theta_bg*Potential*f[index_phi];
        f[index_y    +0] += -    theta_bg*Potential*f[index_phi];

        f[index_mu   +0] += -background.dysc_deta*FH_constants::gamma_N*background.xc*p_em*mu_bg;
        f[index_theta+0] +=  background.dysc_deta*FH_constants::gamma_T*background.xc*p_em*mu_bg;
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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            f[SD_index+1] = Doppler*Mb_y00[index]*background.dtau_deta/3.0;
        }

        // Boosting theta_bg
        f[index_theta+1] += Doppler*background.dtau_deta*3.0*theta_bg/3.0;
        f[index_y    +1] += Doppler*background.dtau_deta*    theta_bg/3.0;
        f[index_v_b    ] +=-Doppler*background.dtau_deta*4.0*theta_bg/background.R;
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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            f[SD_index+0] = -Potential*Mb_y00[index]*f[index_phi];
        }
        // Boosting theta_bg
        f[index_theta+0] += -3.0*theta_bg*Potential*f[index_phi];
        f[index_y    +0] += -    theta_bg*Potential*f[index_phi];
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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;

            f[SD_index+0] = -Potential*Mb_y00[index]*f[index_phi];
            f[SD_index+1] =  Potential*Mb_y00[index]*kv*Psi/3.0;
        }
        // Boosting theta_bg
        f[index_theta+0] += -3.0*theta_bg*Potential*f[index_phi];
        f[index_y    +0] += -    theta_bg*Potential*f[index_phi];

        f[index_theta+1] +=  3.0*theta_bg*Potential*kv*Psi/3.0;
        f[index_y    +1] +=      theta_bg*Potential*kv*Psi/3.0;
    }
    else if(col>index_neutrino+2 && col<index_neutrino+n_neutrino)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        int l=col-index_neutrino-1;
        f[index_neutrino+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_neutrino+1;
        if(index_neutrino+l<index_neutrino+n_neutrino) f[index_neutrino+l]=kv/(2.0+1.0/l);

        if(col+1==index_neutrino+n_neutrino) f[col]=-(1.0+l)/background.eta;
        if(col+2==index_neutrino+n_neutrino) f[col+1]=kv;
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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            f[SD_index+0] = -Potential*Mb_y00[index]*f[index_phi];
        }
        // Boosting theta_bg
        f[index_theta+0] += -3.0*theta_bg*Potential*f[index_phi];
        f[index_y    +0] += -    theta_bg*Potential*f[index_phi];

        f[index_mu   +0] += -background.dysc_deta*FH_constants::gamma_N*background.xc/2.0*p_em*mu_bg;
        f[index_theta+0] +=  background.dysc_deta*FH_constants::gamma_T*background.xc/2.0*p_em*mu_bg;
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

        // SD equations
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            f[SD_index+0] = -Potential*Mb_y00[index]*f[index_phi];
            f[SD_index+1] =  Potential*Mb_y00[index]*kv*Psi/3.0;
        }
        // Boosting theta_bg
        f[index_theta+0] += -3.0*theta_bg*Potential*f[index_phi];
        f[index_y    +0] += -    theta_bg*Potential*f[index_phi];

        f[index_theta+1] +=  3.0*theta_bg*Potential*kv*Psi/3.0;
        f[index_y    +1] +=      theta_bg*Potential*kv*Psi/3.0;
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
    // SD equations
    else if(col>index_y && col<index_y+(yn_max+2)*n_yn)
    {
        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            if (col < SD_index) break;
            if (col > SD_index+n_yn) continue;
            // Regular propagation
            if (col==SD_index+0)
            {
                f[SD_index+1] += kv/3.0;

                for (int j_index{0}; j_index<yn_max+2; ++j_index)
                {
                    // Komp matrices
                    int j_SD_index = index_y + j_index*n_yn;
                    f[j_SD_index+0] += background.dysc_deta*Mk_y10_PDE[j_index];
                }
            }
            else if (col==SD_index+1)
            {
                f[SD_index+0] += -kv;
                f[SD_index+2] += 2.0/5.0*kv;

                f[SD_index+1] -= background.dtau_deta;
            }
            else if (col==SD_index+2)
            {
                f[SD_index+1] += -2.0/3.0*kv;
                f[SD_index+2] -= 9.0/10.0*background.dtau_deta;
                f[SD_index+3] = kv/(2.0+1.0/3.0);
            }
            else if(col>SD_index+2 && col<SD_index+n_yn)
            {
                int l=col-SD_index-1;
                f[SD_index+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

                l=col-SD_index;
                f[SD_index+l]-=background.dtau_deta;

                l=col-SD_index+1;
                if(SD_index+l<SD_index+n_yn) f[SD_index+l]=kv/(2.0+1.0/l);

                if(col+1==SD_index+n_yn) f[col] = -(1.0+l)/background.eta - background.dtau_deta;
                if(col+2==SD_index+n_yn) f[col+1] = kv;
            }
        }

        if (col==index_mu)
        {
            f[index_mu   +0] += -background.dysc_deta*FH_constants::gamma_N*background.xc;
            f[index_theta+0] +=  background.dysc_deta*FH_constants::gamma_T*background.xc;
        }
    }
    // Background
    else if (col>index_y_bg && col<index_y_bg+yn_max+2)
    {
        double phi_prime = (background.kappa*(background.del_rho_m0+4.0*background.del_rho_r0)-kv*kv*phi)/3.0/background.Hc + background.Hc*background.psi;

        for (int index{0}; index<yn_max+2; ++index)
        {
            int SD_index = index_y + index*n_yn;
            f[SD_index+0] += background.dysc_deta*p_sc*delta_b*Mk_y00_PDE[index];
            f[SD_index+1] += Doppler*background.dtau_deta*v_b/3.0*Mb_y00_PDE[index];

            f[SD_index+0] += -Potential*Mb_y00_PDE[index]*phi_prime;
            f[SD_index+1] +=  Potential*kv/3.0*Mb_y00_PDE[index]*background.psi;

            f[index_y_bg + index] += background.dysc_deta*Mk_y00_PDE[index];
        }

        // Photon injection
        if (col == index_mu_bg)
        {
            f[index_mu_bg   ] += -background.dysc_deta*FH_constants::gamma_N*background.xc;
            f[index_theta_bg] +=  background.dysc_deta*FH_constants::gamma_T*background.xc;

            f[index_mu   +0] += -background.dysc_deta*FH_constants::gamma_N*background.xc*p_em*(delta_b + theta_0/2.0);
            f[index_theta+0] +=  background.dysc_deta*FH_constants::gamma_T*background.xc*p_em*(delta_b + theta_0/2.0);
        }
        if (col == index_theta_bg)
        {
            // Boosting theta_bg
            f[index_theta+0] += -3.0* Potential*phi_prime;
            f[index_y    +0] += -     Potential*phi_prime;

            f[index_theta+1] +=  3.0*(Potential*kv*background.psi + Doppler*background.dtau_deta*v_b)/3.0;
            f[index_y    +1] +=      (Potential*kv*background.psi + Doppler*background.dtau_deta*v_b)/3.0;

            f[index_v_b    ] +=-Doppler*background.dtau_deta*4.0*v_b/background.R;
        }
    }

    return;
}
