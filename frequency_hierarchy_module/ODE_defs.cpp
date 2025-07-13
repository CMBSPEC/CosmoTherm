//============================================================================//
// Author: Tom Kite and Jens Chluba (April 2022)
// Last modification: August 2022
// University of Manchester
// All rights reserved.
//============================================================================//
//
// variables relative to Ma and Bertschinger:
//
// psi --> psi
// phi --> - phi
// Theta_l = F_l/4
// Theta_0 = delta/4
// Theta_1 = theta/3/k
// Theta_2 = sigma/2
//
//============================================================================//

#include <unordered_map>
#include <algorithm>

#include "Integration_routines.h"
#include "freq_hierarchy.hpp"

//string Komp_data="frequency_hierarchy_module/matrices/";
string Komp_data="frequency_hierarchy_module/matrices-v2.0/";

//============================================================================//
// general FH ODE definitions
//============================================================================//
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
vector<double> FH_ODE_def::get_state() const
{
    vector<double> rval{_state.z};
    for (double val : _state.y)
        rval.push_back(val);
    return rval;
}

//============================================================================//
// modelling of pre-loaded recombination history
//============================================================================//
recombination_splines::recombination_splines(string model)
{ initialise(model); }

recombination_splines::~recombination_splines()
{
    for(int i=0; i<(int)spline_index.size(); i++)
        free_spline_JC(spline_index[i], "recombination_splines::~recombination_splines");
        
    spline_index.clear();
};

//============================================================================//
void recombination_splines::initialise(string model)
{
    //cout << " loading recombination splines " << model << endl;
    
    if(model.compare(0, 9, "s2e_model")==0) model.erase(0, 10);
    else return;

    int mlen=model.length();
    if(mlen==0) throw_error("recombination_splines", "set as s2e_model-[model]", 1);

    string path="./frequency_hierarchy_module/Ne-models/";
    string Nefile, s2efile;
    double sig2b=0.0;

    if(model.compare(0, 6, "Planck")==0) path+="Planck-database/";
    else if(model.compare(0, 7, "high-H0")==0) path+="high-H0-database/";
    else throw_error("recombination_splines", "unknown database", 1);

    //========================================================================//
    // setup for precomputed recombination history
    //========================================================================//
    if(model.compare(mlen-2, mlen, "St")==0)
    {
        Nefile=path+"NeSt.dat";
        s2efile=path+"M2sSt.dat";
        sig2b=0.0;
    }
    else if(model.compare(mlen-4, mlen, "0.25")==0)
    {
        Nefile=path+"Nesig025.dat";
        s2efile=path+"M2s025.dat";
        sig2b=0.25;
    }
    else if(model.compare(mlen-3, mlen, "0.5")==0)
    {
        Nefile=path+"Nesig05.dat";
        s2efile=path+"M2s05.dat";
        sig2b=0.5;
    }
    else if(model.compare(mlen-3, mlen, "1.0")==0)
    {
        Nefile=path+"Nesig1.dat";
        s2efile=path+"M2s1.dat";
        sig2b=1.0;
    }
    else if(model.compare(mlen-3, mlen, "2.0")==0)
    {
        Nefile=path+"Nesig2.dat";
        s2efile=path+"M2s2.dat";
        sig2b=2.0;
    }
    else throw_error("recombination_splines", "unknown model", 2);
    
    load_recombination_info(Nefile, s2efile, sig2b);
}

//============================================================================//
// to use precomputed recombination history
//============================================================================//
void recombination_splines::load_recombination_info(string Nefile, string s2efile, double sig2b)
{
    // import data
    vector<vector<double> > Ne_Data =load_data_from_file(Nefile , 2, 0);
    vector<vector<double> > s2e_Data=load_data_from_file(s2efile, 2, 0);

    vector<double> zarr, yarr;
    for (size_t i=0; i<Ne_Data.size(); ++i)
    {
        zarr.push_back(log(Ne_Data[i][0]));
        yarr.push_back(log(Ne_Data[i][1]));
    }

    spline_index.push_back(calc_spline_coeffies_JC((int)zarr.size(), &zarr[0], &yarr[0],
                                                   "recombination_splines::Ne_model"));
                           
    zarr.clear(); yarr.clear();
    for (size_t i=0; i<s2e_Data.size(); ++i)
    {
        zarr.push_back(log(s2e_Data[i][0]));
        yarr.push_back(log(1.0e-30+s2e_Data[i][1]*(exp(sig2b)-1.0)));
    }

    spline_index.push_back(calc_spline_coeffies_JC((int)zarr.size(), &zarr[0], &yarr[0],
                                                   "recombination_splines::s2e_model"));
    
    return;
}

//============================================================================//
double recombination_splines::eval_spline(const double& z, int index)
{
    double lzmax=Get_xmax_spline(index, "recombination_splines::eval_spline");
    double lzmin=Get_xmin_spline(index, "recombination_splines::eval_spline");
    double lz=min(max(log(z), lzmin*1.00001), lzmax/1.00001);

    return calc_spline_JC(lz, index);
}

double recombination_splines::Ne_model(const double& z)
{
    if(spline_index.size()==0) throw_error("recombination_splines::Ne_model", "not set", 1);
    return exp(eval_spline(z, spline_index[0]));
}

double recombination_splines::s2e_model(const double& z)
{
    if(spline_index.size()==0) throw_error("recombination_splines::s2e_model", "not set", 1);
    return exp(eval_spline(z, spline_index[1]));
}

//============================================================================//
// yn setups
//============================================================================//
yn_system::yn_system(Cosmos* cosm_ptr, yn_system_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;
    heater  = new No_heating{};
    
    mixing_matrix = FH_read_matrix(Komp_data+"Y" + to_string(pars.n_max) + "/MkF.dat");
    mixing_matrix.insert(mixing_matrix.begin(), 1, vector<double>(mixing_matrix[0].size(), 0.0));
    for (vector<double>& row : mixing_matrix)
    {
        row.insert(row.begin(), 1, 0.0);
        row.push_back(0.0);
    }

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    xc_functions.init(*cosm_ptr, pars.xc_treatment);

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();
}

//============================================================================//
int yn_system::set_indices()
{
    int counter = 0;
    index_map["theta_bg"] = counter++;
    for (int i{0}; i<=pars.n_max; ++i)
        index_map["y_" + to_string(i) + "_bg"] = counter++;
    index_map["mu_bg"] = counter++;
    
    index_theta = index_map["theta_bg"];
    index_y     = index_map["y_0_bg"];
    index_mu    = index_map["mu_bg"];
    
    return counter;
}

//============================================================================//
void yn_system::background_update(double z)
{
    if(bg.zv == z) return;

    bg.zv = z;
    bg.Hz = cosm->H(z);
    bg.tcos = splines->tcos(z);

    bg.theta_cmb = cosm->ThetaCMB(z);
    bg.dtau_deta = cosm->dtau_deta(z);
    bg.dysc_deta = bg.dtau_deta*bg.theta_cmb;
    bg.deta_dz = cosm->deta_dz(z);

    bg.xc   = xc_functions.get_x_crit(z);
    bg.aT   = bg.dysc_deta*bg.xc*FH_constants::gamma_T;
    bg.amu  = bg.dysc_deta*bg.xc*FH_constants::gamma_N;
}

//============================================================================//
void yn_system::def_ODE(int, double z, double* state, double *f, int col)
{
    background_update(z);

    for (int i{0}; i<number_eqs; ++i) f[i] = 0.0;

    vector<double> eval_vec(number_eqs);
    for (int i{0}; i<number_eqs; ++i)
        eval_vec[i] = (col < 0) ? state[i] : (col == i) ? 1.0  : 0.0;

    // dYi/dt = KYi = sum MIX_ij Yj
    int index = 0;
    for (const double& val : M_dot_V(mixing_matrix, eval_vec))
        f[index++] += bg.dysc_deta*val;

    // Photon injection
    f[index_theta] += bg.aT *eval_vec.back();
    f[index_mu   ] -= bg.amu*eval_vec.back();

    // Heating
    if (col < 0)
        f[index_y] += heater->eval(bg)/(-bg.deta_dz)/4.0;

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= bg.deta_dz;

    return;
}

//============================================================================//
//
// general ODE setup routines for anisotropies
//
//============================================================================//

//============================================================================//
// new Thomson terms from electron density fluctuations
//============================================================================//
double f_G_deltae_norm(double taus, double sigmae)
{
    double s2=sigmae*sigmae;
    return taus*s2;
}

double f_G_deltae(double taus, double sigmae)
{
    double s2=sigmae*sigmae;
    return taus*s2*exp(-taus*taus*s2);
}

double f_LN_deltae_norm(double taus, double sigmae)
{
    double s2=sigmae*sigmae;
//    double s2=log(1.0+sigmae*sigmae); // this fixes the same variance as for Gaussian case
    return taus * (exp(s2)-1.0) * exp(-s2/4.0);
}

double f_LN_deltae(double taus, double sigmae)
{
    double s2=sigmae*sigmae;
//    double s2=log(1.0+sigmae*sigmae); // this fixes the same variance as for Gaussian case
    return taus * (exp(s2)-1.0) * exp(-s2/4.0) * exp(-taus*(2.0+taus)*s2);
}

//============================================================================//
void update_deltae_terms(double z, Cosmos &cosm,
                         bg_quantities &bg,
                         aniso_system_pars &pars,
                         recombination_splines &rec)
{
    bg.f1=bg.f2=bg.f3=bg.f2P=0.0;

    if(pars.delta_e_model=="none" || z>=pars.zcrit) return;
    
    double (*f_sel)  (double, double)=(pars.stat_model=="Gaussian" ? f_G_deltae      : f_LN_deltae     );
    double (*f_sel_N)(double, double)=(pars.stat_model=="Gaussian" ? f_G_deltae_norm : f_LN_deltae_norm);
    
    double Gamma=bg.dtau_deta;
    double tau_s=Gamma*bg.r_s;
    
    //============================================================================//
    // redshift scalings for tauc and sigmae
    //============================================================================//
    //bg.tauc  =bg.tauc  /(1.0+(1.0+z)/3000.0);
    //bg.sigmae=bg.sigmae/(1.0+(1.0+z)/5000.0);

    // main parameters
    if(pars.delta_e_model=="tau_c-sigma_e")
    {
        double tau_n=cosm.dtau_deta(1100.0)*cosm.r_s(1100.0);
        bg.tauc  =pars.tau_r * tau_s/tau_n; // * pow((1.0+z)/1100.0, -0.5);

        // M1 high-z
        //bg.tauc  =pars.tau_r * tau_s/tau_n /(1.0+pow((1.0+z)/1200.0, 1));
        bg.tauc  =pars.tau_r * tau_s/tau_n /(1.0+pow((1.0+z)/1200.0, 2));
/*
        // M1 lox-z
        bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/2000.0, -1));
        bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/1500.0, -1));
        //bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/1200.0, -1));
        bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/1000.0, -1));
        bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/1000.0, -0.5));
        bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/1000.0, -1.5));
        bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/1000.0, -0.25));
        bg.tauc  =pars.tau_r /(1.0+pow((1.0+z)/1000.0, -2.0));
*/
        bg.sigmae=pars.sigma_r;             // * pow((1.0+z)/1100.0, -1.5);
        bg.zetae =bg.tauc*bg.sigmae*bg.sigmae;
    }
    else if(pars.delta_e_model=="zeta_e-Deta_c")
    {
        bg.zetae =pars.zeta_r;
        bg.tauc  =Gamma*pars.Deta_r*1.0e-3*const_Mpc;
        bg.sigmae=min(5.0, sqrt(bg.zetae/bg.tauc));
        bg.zetae =bg.tauc*bg.sigmae*bg.sigmae;
    }
    else if(pars.delta_e_model=="zeta_e-tau_c")
    {
        double tau_n=cosm.dtau_deta(1100.0)*cosm.r_s(1100.0);
        bg.zetae =pars.zeta_r;
        bg.tauc  =pars.tau_r * tau_s/tau_n;
        bg.sigmae=min(5.0, sqrt(bg.zetae/bg.tauc));
        bg.zetae =bg.tauc*bg.sigmae*bg.sigmae;
    }
    else if(pars.delta_e_model=="zeta_e-sigma_e")
    {
        bg.zetae =pars.zeta_r;
        bg.sigmae=pars.sigma_r;
        bg.tauc  =bg.zetae/f_sel_N(1.0, bg.sigmae);
    }
    else if(pars.delta_e_model=="zeta_e-Deta_c_rs")
    {
        bg.zetae =pars.zeta_r;
        bg.tauc  =tau_s*pars.Deta_r_rs;
        bg.sigmae=min(5.0, sqrt(bg.zetae/bg.tauc));
        bg.zetae =bg.tauc*bg.sigmae*bg.sigmae;
    }
    else if(pars.delta_e_model.compare(0, 9, "s2e_model")==0)
    {
        if(z<5000 && z>10.0)
        {
            bg.sigmae=sqrt(rec.s2e_model(z));
            bg.dtau_deta*=rec.Ne_model(z)/cosm.Ne(z);
        }
        else bg.sigmae=0.0;
        
        //bg.tauc  =tau_s*pars.Deta_r_rs;
        bg.tauc  =Gamma*pars.Deta_r*1.0e-3*const_Mpc;
        bg.zetae =f_sel_N(bg.tauc, bg.sigmae);
    }
    else throw_error("update_deltae_terms", "unknown mode", 2);

    bg.alpha=Gamma/bg.tauc; // == 1 / Delta eta_c

    //============================================================================//
    // settings for approximate treatment
    //============================================================================//
    double fsup = 1.0; // (1.0+log(1.0+bg.tauc)); // (1.0+bg.tauc); // exp(bg.tauc);
    bg.f1 =f_sel((1.0+1.0/bg.R)*bg.tauc, bg.sigmae) / fsup;
    bg.f2 =f_sel( 9.0/10.0     *bg.tauc, bg.sigmae) / fsup;
    bg.f3 =f_sel(               bg.tauc, bg.sigmae) / fsup;
    bg.f2P=(10.0*bg.f3-3.0*f_sel(3.0/10.0*bg.tauc, bg.sigmae))/7.0 / fsup;

/*
    //============================================================================//
    // settings for approximate treatment (inverse Ansatz)
    //============================================================================//
    bg.f1=(1.0+1.0/bg.R)*bg.tauc*bg.sigmae*bg.sigmae;
    bg.f2= 9.0/10.0     *bg.tauc*bg.sigmae*bg.sigmae;
    bg.f3=               bg.tauc*bg.sigmae*bg.sigmae;
    
    bg.f1=bg.f1/(1.0+bg.f1);
    bg.f3=bg.f3/(1.0+bg.f3);

    if(pars.include_pol)
    {
        bg.f2P=13.0/10.0*bg.tauc*bg.sigmae*bg.sigmae;
        bg.f2 =29.0/30.0*bg.tauc*bg.sigmae*bg.sigmae;;
        
        bg.f2P=bg.f2P/(1.0+bg.f2P);
        bg.f2 =bg.f2 /(1.0+bg.f2 );
    }
*/
    //============================================================================//
    // plot some info
    //============================================================================//
//    cout << " variables = " << pars.delta_e_model << " stat = " << pars.stat_model << endl;
//    cout << " z = " << z << " tau_c = " << bg.tauc << " sigma_e = " << bg.sigmae << " zeta_e = " << bg.zetae;
//    cout << " r_s / Deta_c = " << bg.alpha*bg.r_s << " Deta_r_rs = " << pars.Deta_r_rs
//         << " alpha / Gamma = " << bg.alpha / Gamma << endl;
//    cout << z << " f1 = " << bg.f1 << " f2 = " << bg.f2 << " f3 = " << bg.f3 << " " << f_sel_N(bg.tauc, bg.sigmae) << endl;
    //if(z<1500) wait_f_r();
    
    return;
}

//============================================================================//
vector<double> compute_Lambda(double sigmae, aniso_system_deltae_pars &pars)
{
    vector<double> LAM(pars.pmax+3, 0.0);
    double s2=sigmae*sigmae;
    
    if(pars.stat_model=="Gaussian")
    {
        // lambda_p=0 for odd p and lambda_p=(p-1)!! sigma^2p otherwise
        LAM[0]=1.0;
        for(int p=2; p<(int)LAM.size(); p+=2) LAM[p]=s2*LAM[p-2];
    }
    else if(pars.stat_model=="log-normal")
    {
        LAM[0]=0.0; LAM[1]=s2;

        vector<double> rho(LAM.size(), 0.0);
        rho[0]=1.0; rho[1]=-s2/2.0;

        for(int p=2; p<(int)LAM.size(); p++)
        {
            rho[p]=-s2/2.0*rho[p-1]+(p-1)*s2*rho[p-2];
            LAM[p]= s2/2.0*LAM[p-1]+(p-1)*s2*LAM[p-2]+s2*rho[p-1];
        }
    }
    else throw_error("compute_Lambda", "unknown choice", 5);
    
    //for(int p=0; p<(int)LAM.size(); p++) cout << p << " " << LAM[p] << endl;
    //wait_f_r();
    
    return LAM;
}

//============================================================================//
// adiabatic initial conditions
//============================================================================//
void set_adiabatic_FH(double ktau, double R_Nu,
                      int neq, int index_phi,
                      int index_delta_dm, int index_v_dm,
                      int index_delta_b, int index_v_b,
                      int index_theta, int index_neutrino,
                      double* state)
{
    // reset everything
    for (int i{0}; i<neq; ++i) state[i] = 0.0;

    // Ma & Bertschinger -> C = 0.5
    double A_zeta  =  1.0;
    double psi     =  10.0/(15.0+4.0*R_Nu)*A_zeta;
    double delta_g = -2.0*psi;
    double theta_c =  ktau*psi/2.0;

    // phi
    state[index_phi     ] = -(1.0+2.0/5.0*R_Nu)*psi;
    // delta_dm
    state[index_delta_dm] = 3.0/4.0*delta_g;
    // v_dm
    state[index_v_dm    ] = theta_c;
    // delta_b
    state[index_delta_b ] = 3.0/4.0*delta_g;
    // v_b
    state[index_v_b     ] = theta_c;

    // neutrino_0
    state[index_neutrino+0] += delta_g/4.0;
    // neutrino_1
    state[index_neutrino+1] += theta_c/3.0;
    // neutrino_2
    state[index_neutrino+2] += ktau*theta_c/15.0;

    // theta_0
    state[index_theta+0] = delta_g/4.0;
    // theta_1
    state[index_theta+1] = theta_c/3.0;
}

//============================================================================//
// common algebraic update
//============================================================================//
void algebraic_update_FH(double z, double kv, bg_quantities &bg,
                         int index_phi, int index_delta_dm, int index_delta_b,
                         int index_v_b, int index_theta, int index_neutrino,
                         double* state, int col)
{
    bg.dpsi = 0.0;

    if(col<0)
    {
        double phi      = state[index_phi];
        double delta_dm = state[index_delta_dm];
        double delta_b  = state[index_delta_b];
        double neut_0   = state[index_neutrino+0];
        double neut_2   = state[index_neutrino+2];
        double theta_0  = state[index_theta+0];
        double theta_2  = state[index_theta+2];

        bg.del_rho_m0 = bg.rho_dm*delta_dm + bg.rho_b*delta_b;
        bg.del_rho_r0 = bg.rho_g*theta_0 + bg.rho_Nu*neut_0;
        bg.del_rho_r2 = bg.rho_g*theta_2 + bg.rho_Nu*neut_2;

        bg.psi = -8.0*bg.kappa/kv/kv*bg.del_rho_r2 - phi;
    }
    else if(col==index_phi)
    {
        bg.dpsi = -1.0;
    }
    else if(col==index_theta+2)
    {
        bg.dpsi = -8.0*bg.kappa/kv/kv*bg.rho_g;
    }
    else if(col==index_neutrino+2)
    {
        bg.dpsi = -8.0*bg.kappa/kv/kv*bg.rho_Nu;
    }
}

//============================================================================//
// Liouville terms
//============================================================================//
void add_Liouville_terms(double kv, double eta,
                         double *state, double *f,
                         int index, int n_ell)
{
    // kv == wavenumber of mode
    // index == monopole index for relevent species
    f[index+0] += -kv*state[index+1];

    for(int l=1; l<n_ell-1; l++)
        f[index+l] += kv/(2.0+1.0/l)*(state[index+l-1]-(1.0+1.0/l)*state[index+l+1]);

    // JC: in Ma & Bertschinger Nu equation was not simplified.
    // However, this form applies to both Nu and gamma
    int lmax=n_ell-1; // == lmax
    f[index+lmax] += kv*state[index+lmax-1]-(1.0+lmax)/eta*state[index+lmax];

    return;
}

void add_Liouville_jac_terms(double kv, double eta, double *f,
                             int index, int n_ell, int col)
{
    // kv == wavenumber of mode
    // index == monopole index for relevent species
    int ell=col-index;
    
    if(ell==1) f[index+0] += -kv;

    int l=ell+1;
    if(l>0 && l<n_ell-1) f[index+l] += kv/(2.0+1.0/l);
    
    l=ell-1;
    if(l>0 && l<n_ell-1) f[index+l] +=-kv/(2.0+1.0/l)*(1.0+1.0/l);
    
    int lmax=n_ell-1; // == lmax
    if(ell==lmax-1) f[index+lmax] += kv;
    if(ell==lmax  ) f[index+lmax] += -(1.0+lmax)/eta;

    return;
}

//============================================================================//
// Thomson scattering terms
//============================================================================//
void add_Thomson_terms(const bg_quantities &bg, double *state,
                       double *f, bool include_pol,
                       int index_v_b, int index_theta, int index_theta_P,
                       int n_theta)
{
    double vt_b    = state[index_v_b    ];
    double Theta1  = state[index_theta+1];
    double Theta2  = state[index_theta+2];

    // baryon velocity and dipole equation
    f[index_v_b]     += 3.0*bg.dtau_deta/bg.R*(Theta1-vt_b/3.0) * (1.0-bg.f1);
    f[index_theta+1] +=    -bg.dtau_deta     *(Theta1-vt_b/3.0) * (1.0-bg.f1);

    // photon quadrupole
    if(!include_pol) f[index_theta+2] += -0.9*bg.dtau_deta*Theta2 * (1.0-bg.f2);

    for(int l=3; l<n_theta; l++)
        f[index_theta+l] += -bg.dtau_deta*state[index_theta+l] * (1.0-bg.f3);

    if(include_pol)
    {
        double G0 = state[index_theta_P+0];
        double G2 = state[index_theta_P+2];

        f[index_theta  +2] +=    -bg.dtau_deta *  Theta2        * (1.0-bg.f3 );
        f[index_theta  +2] += 0.1*bg.dtau_deta * (Theta2+G0+G2) * (1.0-bg.f2P);
        f[index_theta_P+0] += 0.5*bg.dtau_deta * (Theta2+G0+G2) * (1.0-bg.f2P);
        f[index_theta_P+2] += 0.1*bg.dtau_deta * (Theta2+G0+G2) * (1.0-bg.f2P);

        for(int l=0; l<n_theta; l++)
            f[index_theta_P+l] += -bg.dtau_deta*state[index_theta_P+l] * (1.0-bg.f3);
    }
    
    return;
}

void add_Thomson_jac_terms(const bg_quantities &bg, double *f, bool include_pol,
                           int index_v_b, int index_theta, int index_theta_P,
                           int n_theta, int col)
{
    int ellT=col-index_theta;
    int ellP=col-index_theta_P;
    
    // baryon velocity
    if(col==index_v_b)
    {
        f[index_v_b    ] +=-bg.dtau_deta/bg.R * (1.0-bg.f1);
        f[index_theta+1] += bg.dtau_deta/3.0  * (1.0-bg.f1);
    }
    // dipole
    else if(ellT==1)
    {
        f[index_v_b    ] += 3.0*bg.dtau_deta/bg.R * (1.0-bg.f1);
        f[index_theta+1] +=    -bg.dtau_deta      * (1.0-bg.f1);
    }
    // quadrupole
    else if(ellT==2 && !include_pol)
    {
        f[index_theta+2] += -0.9*bg.dtau_deta * (1.0-bg.f2);
    }
    // ell>=3
    else if(ellT>=3 && ellT<n_theta)
    {
        f[index_theta+ellT] += -bg.dtau_deta * (1.0-bg.f3);
    }

    if(include_pol)
    {
        if(ellT==2)
        {
            f[index_theta  +2] +=    -bg.dtau_deta * (1.0-bg.f3 );
            f[index_theta  +2] += 0.1*bg.dtau_deta * (1.0-bg.f2P);
            f[index_theta_P+0] += 0.5*bg.dtau_deta * (1.0-bg.f2P);
            f[index_theta_P+2] += 0.1*bg.dtau_deta * (1.0-bg.f2P);
        }
        else if(ellP==0)
        {
            f[index_theta  +2] +=  0.1*bg.dtau_deta * (1.0-bg.f2P);
            f[index_theta_P+0] +=  0.5*bg.dtau_deta * (1.0-bg.f2P);
            f[index_theta_P+2] +=  0.1*bg.dtau_deta * (1.0-bg.f2P);
        }
        else if(ellP==2)
        {
            f[index_theta  +2] +=  0.1*bg.dtau_deta * (1.0-bg.f2P);
            f[index_theta_P+0] +=  0.5*bg.dtau_deta * (1.0-bg.f2P);
            f[index_theta_P+2] +=  0.1*bg.dtau_deta * (1.0-bg.f2P);
        }
        
        if(ellP>=0 && ellP<n_theta)
            f[index_theta_P+ellP] += -bg.dtau_deta * (1.0-bg.f3);
    }
    
    return;
}

//============================================================================//
// for SD, the velocity contribution is dealt iwth separately
//============================================================================//
void add_Thomson_terms_SD(double dtau_deta,
                          double *state, double *f,
                          int index_0, int n_ell)
{
    f[index_0+2] += 0.1*dtau_deta*state[index_0+2];

    for(int ell=1; ell<n_ell; ell++)
        f[index_0+ell] += -dtau_deta*state[index_0+ell];

    return;
}

void add_Thomson_jac_terms_SD(double dtau_deta,
                              double *state, double *f,
                              int index_0, int n_ell, int col)
{
    int ell=col-index_0;

    // photon temperature terms
    if(ell==2) f[index_0+2] += 0.1*dtau_deta;

    if(ell>=1 && ell<n_ell) f[index_0+ell] += -dtau_deta;
    
    return;
}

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
    kv=k_in/const_Mpc;
    n_neutrino=max(pars.ell_max_nu, 4);
    n_theta   =max(pars.ell_max_T , 4);
    
    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    if(pars.delta_e_model.compare(0, 9, "s2e_model")==0)
        rec_splines.initialise(pars.delta_e_model);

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
double ftau_func(double lz, void *p)
{
    double z=exp(lz);
    return -z*((aniso_system*) p)->dtau_dz_e(z);
}

void aniso_system::construct_visibility_function(int nz)
{
    vector<double> lzarr(nz), ltauz(nz), ldtauz_deta(nz);
    double lz_min=log(1.0e-4), lz_max=log(1.0e+4);
    init_xarr(lz_min, lz_max, lzarr, nz, 0, 0);
    
    double dlnz=lzarr[1]-lzarr[0];
    for(int iz=0; iz<nz; iz++)
    {
        double z=exp(lzarr[iz]);
        bg.dtau_deta = cosm->dtau_deta(z);
        bg.r_s = cosm->r_s(z);
        update_deltae_terms(z, *cosm, bg, pars, rec_splines);
        ldtauz_deta[iz]=log(bg.dtau_deta*(1.0-bg.f3));
    }

    splines_e["dtau_deta"] = bspline(ldtauz_deta.begin(), ldtauz_deta.end(), lz_min, dlnz);

    double epsInt=1.0e-5, epsabs=1.0e-40, a=lz_min;
    
    for(int iz=0; iz<nz; iz++)
    {
        ltauz[iz]=log(1.0e-6+Integrate_gk_GSL(6, a, lzarr[iz], epsInt, epsabs, ftau_func, this));
    }
    
    splines_e["tauz"] = bspline(ltauz.begin(), ltauz.end(), lz_min, dlnz);
}

//============================================================================//
void aniso_system::set_adiabatic(double z)
{
    double ktau = k_Mpc*splines->eta(z);
    double R_Nu = cosm->R_Nu(z);
    
    set_adiabatic_FH(ktau, R_Nu, number_eqs, index_phi,
                     index_delta_dm, index_v_dm,
                     index_delta_b, index_v_b,
                     index_theta, index_neutrino, &_state.y[0]);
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
    bg.dtau_deta = cosm->dtau_deta(z);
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
    algebraic_update_FH(z, kv, bg,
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
// main ODE setup
//============================================================================//
void aniso_system::def_ODE_full(int, double z, double* state, double *f)
{
    double Phi     = state[index_phi    ];
    double vt_dm   = state[index_v_dm   ];
    double delta_b = state[index_delta_b];
    double vt_b    = state[index_v_b    ];

    // all terms related to Psi
    add_Psi_terms(bg.psi, f);

    // Phi equation
    f[index_phi] += ( bg.kappa*(bg.del_rho_m0+4.0*bg.del_rho_r0)-kv*kv*Phi )/(3.0*bg.Hc);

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
    add_Psi_terms(bg.dpsi, f);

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
    algebraic_update(z, state, col);

    for (int i{0}; i<number_eqs; ++i)
        f[i] = 0.0;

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
double aniso_system::get_j_00_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E) return 0.0;

    double phi_prime = _state.dy[index_phi]/bg.deta_dz;
    
    // this is d a^4 rho_r2/d eta and the derivative a^2 bg.rho_g --> -2 bg.rho_g Hc
    double del_rho_r2_prime=(bg.rho_g *_state.dy[index_theta   +2]
                            +bg.rho_Nu*_state.dy[index_neutrino+2])/bg.deta_dz;
    
    double psi_prime = -8.0*bg.kappa/kv/kv*(-2.0*bg.del_rho_r2*bg.Hc
                                                   +del_rho_r2_prime) - phi_prime;
    
    double S_00=bg.g_visi*(_state.y[index_theta] + bg.psi) + bg.f_visi*(psi_prime - phi_prime);
    
    if(pars.delta_e_model!="none")
        S_00+=bg.f_visi*bg.dtau_deta * (bg.f1-bg.f3) * 3.0*_state.y[index_theta+1];
    
    return S_00;
}

double aniso_system::get_j_10_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E) return 0.0;

    double S_10=bg.g_visi*(_state.y[index_v_b]);
    
    if(pars.delta_e_model!="none")
        S_10+=bg.f_visi*bg.dtau_deta * (bg.f1-bg.f3) * (-_state.y[index_v_b]);

    return S_10;
}

double aniso_system::get_j_20_source(PS_request req)
{
    if (req != T && req != E)
        throw_error("aniso_system::get_j_00_source", "Did not recognise variable request");

    if (req == E) return 0.0;

    // This is correct: 1/10*(T2+G0+G2) is the term that gives --> 1/2*(T2+G0+G2)
    // Also suggests 1/10*(T2-sqrt(6)E2) <==> 1/2*(T2+G0+G2) comparing to Hu and White
     
    double Theta2=_state.y[index_theta  +2];
    double G0    =(pars.include_pol ? _state.y[index_theta_P+0] : 0);
    double G2    =(pars.include_pol ? _state.y[index_theta_P+2] : 0);
    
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

    return dum;
}

//============================================================================//
//
// system treating electron density fluctuations
//
//============================================================================//
#include "ODE_defs_aniso_deltae.cpp"

//============================================================================//
//
// yn aniso setup
//
//============================================================================//
yn_aniso_system::yn_aniso_system(Cosmos* cosm_ptr, double k_in, yn_aniso_system_pars pars):
FH_ODE_def{}, cosm{cosm_ptr}, pars{pars}
{
    num_jac = 0;

    // add distortion corrections to temperature equation [TODO: needs fixing]
    pars.corr_Theta=0;

    k_Mpc=k_in;
    kv=k_in/const_Mpc;
    n_neutrino=max(pars.ell_max_nu, 4);
    n_theta   =max(pars.ell_max_T , 4);
    n_FH      =max(pars.ell_max_FH, 4);

    splines = &(spline_cache::get_instance());
    if (!splines->check_initialised())
        splines->initialise(*cosm);

    xc_functions.init(*cosm_ptr, pars.xc_treatment);

    int neq=set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::set_neq(neq);
    FH_ODE_def::initialise();

    //========================================================================//
    // load precomputed mixing matrices
    //========================================================================//
    homogeneous_matrix = FH_read_matrix(Komp_data+"Y" + to_string(pars.n_max) + "/MkF.dat");
    boost_matrix = transpose_matrix(FH_read_matrix(Komp_data+"Y" + to_string(pars.n_max) + "/OF.dat"));

    // Add row to scattering matrix
    homogeneous_matrix = transpose_matrix(homogeneous_matrix);
    homogeneous_matrix.push_back(vector<double>(homogeneous_matrix[0].size(), 0.0));
    homogeneous_matrix = transpose_matrix(homogeneous_matrix);

    homogeneous_matrix_th.push_back(vector<double>(homogeneous_matrix[0].size(), 0.0));
    for (vector<double> row : transpose_matrix(homogeneous_matrix))
            homogeneous_matrix_th.push_back(row);
    homogeneous_matrix_th = transpose_matrix(homogeneous_matrix_th);
    homogeneous_matrix_th.insert(homogeneous_matrix_th.begin(), 1,
                                 vector<double>(homogeneous_matrix_th[0].size(), 0.0));

    boost_matrix_th.push_back(vector<double>(homogeneous_matrix[0].size(), 0.0));
    for (vector<double> row : transpose_matrix(boost_matrix))
        boost_matrix_th.push_back(row);
    boost_matrix_th = transpose_matrix(boost_matrix_th);
    boost_matrix_th.insert(boost_matrix_th.begin(), 1,
                           vector<double>(boost_matrix_th[0].size(), 0.0));
    
    // this is the effect of boosting on the theta_bg term
    if(pars.corr_Theta) boost_matrix_th[0][0] = 3.0;
    // always include Y-sourcing
    boost_matrix_th[1][0] = 1.0;

    //========================================================================//
    // other memory
    //========================================================================//
    y_bg_monopole  .resize(pars.n_max+3, 0.0);
    y_pert_monopole.resize(pars.n_max+3, 0.0);
    
    // scattering and boosting terms
    Mk_y00_th.resize(pars.n_max+3, 0.0);
    Mk_y10_th.resize(pars.n_max+3, 0.0);
    
    // photon source
    D_vec_bg.resize(pars.n_max+3, 0.0);
    D_vec.resize(pars.n_max+3, 0.0);
    
    // heating terms
    Q_vec_bg.resize(pars.n_max+3, 0.0);
    Q_vec.resize(pars.n_max+3, 0.0);
    
    // driving terms
    Db_vec_p.resize(pars.n_max+3, 0.0); Db_vec_v.resize(pars.n_max+3, 0.0);
    b_vec_p .resize(pars.n_max+3, 0.0); b_vec_v .resize(pars.n_max+3, 0.0);
    
    // for jacobian evaluations
    dD_vec_bg=D_vec_bg; dD_vec=D_vec;
    dQ_vec=Q_vec;
    dDb_vec_p=Db_vec_p; dDb_vec_v=Db_vec_v;

    //========================================================================//
    // for sources
    //========================================================================//
    j00_source_vec.resize(pars.n_max+3, 0.0);
    j10_source_vec.resize(pars.n_max+3, 0.0);
    j20_source_vec.resize(pars.n_max+3, 0.0);
}

//============================================================================//
void yn_aniso_system::clear_all_vectors()
{
    y_bg_monopole.clear(); y_pert_monopole.clear();
    
    Mk_y00_th.clear(); Mk_y10_th.clear();
    D_vec_bg.clear(); D_vec.clear();
    Q_vec_bg.clear(); Q_vec.clear();
    
    Db_vec_p.clear(); Db_vec_v.clear();
    b_vec_p.clear(); b_vec_v.clear();

    dD_vec_bg.clear(); dD_vec.clear();
    dQ_vec.clear();
    dDb_vec_p.clear(); dDb_vec_v.clear();
    
    j00_source_vec.clear(); j10_source_vec.clear(); j20_source_vec.clear();

    homogeneous_matrix.clear(); boost_matrix.clear();
    homogeneous_matrix_th.clear(); boost_matrix_th.clear();
}

//============================================================================//
int yn_aniso_system::set_indices()
{
    int counter = 0;
    index_map["phi"] = counter++;
    index_map["delta_dm"] = counter++;
    index_map["v_dm"] = counter++;
    index_map["delta_b"] = counter++;
    index_map["v_b"] = counter++;
    
    for (int i{0}; i<n_neutrino; ++i)
        index_map["nu_" + to_string(i)] = counter++;

    for (int n{0}; n<pars.n_max+1; ++n)
        for (int ell{0}; ell<n_FH; ++ell)
            index_map["y_" + to_string(n) + "_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_FH; ++ell)
        index_map["mu_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_theta; ++ell)
        index_map["theta_" + to_string(ell)] = counter++;

    for (int ell{0}; ell<n_theta; ++ell)
        index_map["thetaP_" + to_string(ell)] = counter++;

    for (int n{0}; n<pars.n_max+1; ++n)
        index_map["y_" + to_string(n) + "_bg"] = counter++;

    index_map["mu_bg"] = counter++;
    index_map["theta_bg"] = counter++;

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
    index_y_bg = index_map["y_0_bg"];
    index_mu_bg = index_map["mu_bg"];
    index_theta_bg = index_map["theta_bg"];

    return counter;
}

//============================================================================//
void yn_aniso_system::set_adiabatic(double z)
{
    double ktau = k_Mpc*splines->eta(z);
    double R_Nu = cosm->R_Nu(z);
    
    set_adiabatic_FH(ktau, R_Nu, number_eqs, index_phi,
                     index_delta_dm, index_v_dm,
                     index_delta_b, index_v_b,
                     index_theta, index_neutrino, &_state.y[0]);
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
    bg.aT   = bg.dysc_deta*bg.xc*FH_constants::gamma_T;
    bg.amu  = bg.dysc_deta*bg.xc*FH_constants::gamma_N;
}

//============================================================================//
void yn_aniso_system::algebraic_update(double z, double* state, int col)
{
    algebraic_update_FH(z, kv, bg,
                        index_phi, index_delta_dm, index_delta_b,
                        index_v_b, index_theta, index_neutrino, state, col);
}

//============================================================================//
void yn_aniso_system::SD_vector_update(double z, double* state, int col)
{
    if (SD_update_z == z && SD_update_col == col) return;
    
    SD_update_z   = z;
    SD_update_col = col;

    // always reset all jacobian terms
    for(int i=0; i<pars.n_max+3; i++)
    {
        dD_vec_bg[i]=dD_vec[i]=0.0;
        dQ_vec[i]=0.0;
        dDb_vec_p[i]=dDb_vec_v[i]=0.0;
    }
    
    double delta_dm = state[index_delta_dm];
    double delta_b  = state[index_delta_b];
    double theta_0  = state[index_theta+0];

    if(col<0)
    {
        // SD vectors background and perturbed level
        y_bg_monopole  [0] = state[index_theta_bg];
        y_pert_monopole[0] = state[index_theta];
        
        // get all monopole terms
        for (int n{0}; n<pars.n_max+2; ++n)
        {
            y_bg_monopole  [n+1] = state[index_y_bg + n];
            y_pert_monopole[n+1] = state[index_y + n*n_FH];
        }

        // compute boosting terms
        if(pars.Potential_driving || pars.Doppler_driving)
        {
            vector<double> Mb_y00_th = M_dot_V(boost_matrix_th, y_bg_monopole);
        
            if(pars.Potential_driving) Db_vec_p=Mb_y00_th;
            if(pars.Doppler_driving  ) Db_vec_v=Mb_y00_th;
        }
        
        b_vec_p=Db_vec_p; b_vec_p[0]+=1.0;
        b_vec_v=Db_vec_v; b_vec_v[0]+=1.0;

        // Kompaneets matrix terms [the Theta terms do not add here]
        Mk_y00_th = M_dot_V(homogeneous_matrix_th, y_bg_monopole);
        Mk_y10_th = M_dot_V(homogeneous_matrix_th, y_pert_monopole);

        // DC and BR emission terms
        D_vec_bg[0]     =  bg.aT *state[index_mu_bg];
        D_vec_bg.back() = -bg.amu*state[index_mu_bg];

        D_vec[0]        =  bg.aT *state[index_mu];
        D_vec.back()    = -bg.amu*state[index_mu];
        
        if(pars.perturbed_therm_em)
        {
            D_vec[0]    +=  bg.aT *state[index_mu_bg]*(delta_b + theta_0/2.0);
            D_vec.back()+= -bg.amu*state[index_mu_bg]*(delta_b + theta_0/2.0);
        }

        // heating terms
        Q_vec_bg[1] = heater->eval(bg)/(-bg.deta_dz)/4.0;
        
        if(pars.perturbed_heating)
            Q_vec[1] = heater->eval_pert(bg, delta_dm+bg.psi)/(-bg.deta_dz)/4.0;
    }
    // distortion terms without condition
    else if(col==index_mu_bg)
    {
        dD_vec_bg[0]     =  bg.aT;
        dD_vec_bg.back() = -bg.amu;
    }
    else if(col==index_mu)
    {
        dD_vec[0]     =  bg.aT;
        dD_vec.back() = -bg.amu;
    }
    // driving term derivatives
    else if(col==index_theta_bg)
    {
        // this only has two non-zero entries
        for (int i{0}; i<2; ++i)
        {
            if(pars.Potential_driving) dDb_vec_p[i]=boost_matrix_th[i][0];
            if(pars.Doppler_driving  ) dDb_vec_v[i]=boost_matrix_th[i][0];
        }
    }
    else if (col>=index_y_bg && col<index_y_bg+pars.n_max+2)
    {
        int icol=col-index_y_bg;
        
        for (int i{0}; i<pars.n_max+2; ++i)
        {
            if(pars.Potential_driving) dDb_vec_p[i+1]=boost_matrix_th[i+1][icol+1];
            if(pars.Doppler_driving  ) dDb_vec_v[i+1]=boost_matrix_th[i+1][icol+1];
        }
    }
   
    if(pars.perturbed_heating)
    {
        if(col==index_delta_dm)
            dQ_vec[1] = heater->eval_pert(bg, 1.0)/(-bg.deta_dz)/4.0;
        else // only cases with dpsi!=0 will matter
            dQ_vec[1] = heater->eval_pert(bg, bg.dpsi)/(-bg.deta_dz)/4.0;
    }
    
    if(pars.perturbed_therm_em)
    {
        if(col==index_delta_b)
        {
            dD_vec[0]    +=  bg.aT *state[index_mu_bg];
            dD_vec.back()+= -bg.amu*state[index_mu_bg];
        }
        else if(col==index_theta)
        {
            dD_vec[0]    +=  bg.aT *state[index_mu_bg]/2.0;
            dD_vec.back()+= -bg.amu*state[index_mu_bg]/2.0;
        }
        else if(col==index_mu_bg)
        {
            dD_vec[0]    +=  bg.aT *(delta_b + theta_0/2.0);
            dD_vec.back()+= -bg.amu*(delta_b + theta_0/2.0);
        }
    }
}

//============================================================================//
void yn_aniso_system::j_source_update()
{
    if (j_update_z == _state.z)
        return;
    
    j_update_z = _state.z;

    double delta_b  = _state.y[index_delta_b];
    double theta_0  = _state.y[index_theta+0];

    double phi_prime = _state.dy[index_phi]/bg.deta_dz;
    
    double del_rho_r2_prime=(bg.rho_g *_state.dy[index_theta   +2]
                            +bg.rho_Nu*_state.dy[index_neutrino+2])/bg.deta_dz;
    
    double psi_prime = -8.0*bg.kappa/kv/kv*(-2.0*bg.del_rho_r2*bg.Hc
                                                   +del_rho_r2_prime) - phi_prime;

    // all source vectors are being set here. No need to reset them
    for (int n{0}; n<pars.n_max+3; ++n)
    {
        // standard terms but with generalized potential driving
        j00_source_vec[n] = y_pert_monopole[n];
        j00_source_vec[n] += (bg.psi + (psi_prime - phi_prime)/bg.dtau_deta)*b_vec_p[n];
        
        // new terms from scattering
        j00_source_vec[n] += bg.theta_cmb*(Mk_y10_th[n] + D_vec[n]
                                           + delta_b*(Mk_y00_th[n] + D_vec_bg[n])
                                           + theta_0/2.0*D_vec_bg[n]) + Q_vec[n];

        // standard terms but with generalized Doppler driving
        j10_source_vec[n] = _state.y[index_v_b]*b_vec_v[n];

        // This is correct: 1/10*(T2+G0+G2) is the term that gives --> 1/2*(T2+G0+G2)
        if ( n==0 )
            j20_source_vec[n] = (_state.y[index_theta+2]
                               + _state.y[index_theta_P]
                               + _state.y[index_theta_P+2])/2.0;
        else
            j20_source_vec[n] = _state.y[index_y + n*n_FH + 2]/2.0;
    }

    // E sources are computed directly below.
    j00_source_vec = r_converter.convert(j00_source_vec);
    j10_source_vec = r_converter.convert(j10_source_vec);
    j20_source_vec = r_converter.convert(j20_source_vec);
    
    // multiply by visiblity
    for (int n{0}; n<pars.n_max+3; ++n)
    {
        j00_source_vec[n]*=bg.g_visi;
        j10_source_vec[n]*=bg.g_visi;
        j20_source_vec[n]*=bg.g_visi;
    }
}

//============================================================================//
void yn_aniso_system::def_ODE(int neq, double z, double* state, double *f, int col)
{
    background_update(z);
    algebraic_update(z, state, col);
    SD_vector_update(z, state, col);

    for (int i{0}; i<number_eqs; ++i)
        f[i] = 0.0;

    if (col < 0 || num_jac == 1)
        def_ODE_full(neq, z, state, f);
    else
        def_ODE_jac(neq, z, state, f, col);

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= bg.deta_dz;
}

//============================================================================//
// Psi terms
//============================================================================//
void yn_aniso_system::add_Psi_terms_T(double Psi, double *f)
{
    double Hc =bg.Hc;
    
    f[index_phi] += Hc*Psi;
    f[index_v_dm] += kv*Psi;
    f[index_v_b] += kv*Psi;
    f[index_neutrino+1] += kv/3.0*Psi;
    f[index_theta+1] += kv/3.0*Psi;
}

void yn_aniso_system::add_Psi_terms_SD(double Psi,
                                       const vector<double> &Db, double *f)
{
    for (int index{0}; index<pars.n_max+2; ++index)
    {
        int SD_index = index_y + index*n_FH;

        // driving terms [comment: Db[0] is for temperature equation, JC]
        f[SD_index+1] += Db[index+1]*kv/3.0*Psi;
    }

    if(pars.corr_Theta)
        f[index_theta+1] += Db[0]*kv/3.0*Psi;
    
    return;
}

void yn_aniso_system::add_Psi_terms(double Psi,
                                    const vector<double> &Db, double *f)
{
    add_Psi_terms_T(Psi, f);
    add_Psi_terms_SD(Psi, Db, f);
}
    
//============================================================================//
// Phi_dot terms
//============================================================================//
void yn_aniso_system::add_Phidot_terms_T(double Phidot, double *f)

{
    f[index_delta_dm] += -3.0*Phidot;
    f[index_delta_b] += -3.0*Phidot;
    f[index_neutrino+0] += -Phidot;
    f[index_theta+0] += -Phidot;
    
    return;
}

void yn_aniso_system::add_Phidot_terms_SD(double Phidot,
                                          const vector<double> &Db, double *f)

{
    for (int index{0}; index<pars.n_max+2; ++index)
    {
        int SD_index = index_y + index*n_FH;

        // driving terms [comment: Db[0] is for temperature equation, JC]
        f[SD_index+0] += -Db[index+1]*Phidot;
    }

    if(pars.corr_Theta)
        f[index_theta+0] += -Db[0]*Phidot;
    
    return;
}

void yn_aniso_system::add_Phidot_terms(double Phidot,
                                       const vector<double> &Db, double *f)
{
    add_Phidot_terms_T(Phidot, f);
    add_Phidot_terms_SD(Phidot, Db, f);
}

//============================================================================//
// main ODE setup
//============================================================================//
void yn_aniso_system::def_ODE_full(int, double z, double* state, double *f)
{
    double Phi = state[index_phi];
    double vt_dm = state[index_v_dm];
    double delta_b = state[index_delta_b];
    double vt_b = state[index_v_b];

    //===========================================================================
    // standard equation part
    //===========================================================================
    // all terms related to Psi
    add_Psi_terms(bg.psi, Db_vec_p, f);
    
    // Phi equation
    f[index_phi] += (bg.kappa*(bg.del_rho_m0+4.0*bg.del_rho_r0)-kv*kv*Phi)/(3.0*bg.Hc);

    // DM equations
    f[index_delta_dm] += - kv*vt_dm;
    f[index_v_dm] += -bg.Hc*vt_dm;

    // baryon equations
    f[index_delta_b] += - kv*vt_b;
    f[index_v_b] += -bg.Hc*vt_b+kv*bg.sig_s2*delta_b;

    // add all terms from Phi
    add_Phidot_terms(f[index_phi], Db_vec_p, f);
    
    // all Liouville terms for nu and photons
    add_Liouville_terms(kv, bg.eta, state, f, index_neutrino, n_neutrino);
    add_Liouville_terms(kv, bg.eta, state, f, index_theta, n_theta);
    add_Liouville_terms(kv, bg.eta, state, f, index_theta_P, n_theta);

    // these are all the Thomson terms, including polarization corrections if activated
    add_Thomson_terms(bg, state, f, 1, index_v_b, index_theta, index_theta_P, n_theta);

    //===========================================================================
    // SD equations
    //===========================================================================
    // Homogeneous part
    //---------------------------------------------------------------------------
    // Kompaneets terms for yn
    for (int i{0}; i<pars.n_max+2; ++i)
        f[index_y_bg+i] += bg.dysc_deta*Mk_y00_th[i+1];

    // Background D^(0) vector (photon injection, BR and DC physics)
    f[index_theta_bg] += D_vec_bg[0];
    f[index_mu_bg   ] += D_vec_bg.back();

    // Heating
    f[index_y_bg] += Q_vec_bg[1]; // Q_vec_bg[0] <--> index_theta_bg equation

    //---------------------------------------------------------------------------
    // inhomogeneous part
    //---------------------------------------------------------------------------
    for (int index{0}; index<pars.n_max+2; ++index)
    {
        int SD_index = index_y + index*n_FH;

        // normal propagation and Thomson terms
        add_Liouville_terms(kv, bg.eta, state, f, SD_index, n_FH);
        add_Thomson_terms_SD(bg.dtau_deta, state, f, SD_index, n_FH);

        // Kompaneets terms for yn
        f[SD_index+0] += bg.dysc_deta*Mk_y10_th[index+1];

        if(pars.perturbed_therm_sc)
            f[SD_index+0] += bg.dysc_deta*Mk_y00_th[index+1]*delta_b;

        // Doppler driving term [comment: Db_vec[0] is for temperature equation, JC]
        f[SD_index+1] += bg.dtau_deta*Db_vec_v[index+1]*vt_b/3.0;
    }

    // Effects of D^(0) + D^(1) (photon injection, BR and DC physics)
    f[index_mu+0] += D_vec.back();

    // perturbed heating term (if set)
    f[index_y+0] += Q_vec[1];

//    // add corrections to standard system
//    if(pars.corr_Theta)
//    {
//        throw_error("yn_aniso_system::def_ODE_full", "need to check!", 10);
//
//        // photon production term
//        f[index_theta+0] += D_vec[0];
//
//        // correction to boosting term
//        f[index_theta+1] += bg.dtau_deta*Db_vec_v[0]*vt_b/3.0;
//
//        // correction to velocity equation to balance corresponding source
//        f[index_v_b] += bg.dtau_deta/bg.R*(-4.0*Db_vec_v[0]/3.0*vt_b);
//    }
    
    return;
}

//============================================================================//
// analytic jacobian setup
//============================================================================//
void yn_aniso_system::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    double Phi = state[index_phi];
    double delta_b = state[index_delta_b];
    double vt_b = state[index_v_b];

    //===========================================================================
    // standard equations
    //===========================================================================
    add_Psi_terms(bg.dpsi, Db_vec_p, f);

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
        f[index_v_dm] +=-bg.Hc;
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

    //===========================================================================
    // SD specific equations
    //===========================================================================
    if(col==index_delta_b)
    {
        for (int index{0}; pars.perturbed_therm_sc && index<pars.n_max+2; ++index)
        {
            // monopole term for each y_i
            int SD_index = index_y + index*n_FH;
            
            f[SD_index+0] += bg.dysc_deta*Mk_y00_th[index+1];
        }
    }
    if(col==index_v_b)
    {
        for (int index{0}; index<pars.n_max+2; ++index)
        {
            // monopole term for each y_i
            int SD_index = index_y + index*n_FH;
            
            // Doppler driving term [comment: Db_vec[0] is for temperature equation, JC]
            f[SD_index+1] += bg.dtau_deta*Db_vec_v[index+1]/3.0;
        }
    }

    //---------------------------------------------------------------------------
    // Homogeneous derivatives with respect to background y0, y1, ..., yN, mu
    //---------------------------------------------------------------------------
    else if (col>=index_y_bg && col<index_y_bg+pars.n_max+2)
    {
        int icol=col-index_y_bg;

        // Kompaneets terms for yn
        for (int i{0}; i<pars.n_max+2; ++i)
        {
            f[index_y_bg+i] += bg.dysc_deta*homogeneous_matrix_th[i+1][icol+1];
        }

        //-----------------------------------------------------------------------
        // coupling to inhomogeneous part
        //-----------------------------------------------------------------------
        // potential terms
        add_Psi_terms_SD(bg.psi, dDb_vec_p, f);
        double phi_prime=(bg.kappa*(bg.del_rho_m0+4.0*bg.del_rho_r0)-kv*kv*Phi)/(3.0*bg.Hc);
        phi_prime+=bg.Hc*bg.psi;
        add_Phidot_terms_SD(phi_prime, dDb_vec_p, f);

        // perturbed scattering and Doppler terms
        for (int index{0}; index<pars.n_max+2; ++index)
        {
            // monopole term for each y_i
            int SD_index = index_y + index*n_FH;
            
            if(pars.perturbed_therm_sc)
                f[SD_index+0] += bg.dysc_deta*homogeneous_matrix_th[index+1][icol+1]*delta_b;

            // Doppler driving term [comment: Db_vec[0] is for temperature equation, JC]
            f[SD_index+1] += bg.dtau_deta*dDb_vec_v[index+1]*vt_b/3.0;
        }
    }

    //---------------------------------------------------------------------------
    // inhomogeneous Kompaneets part
    //---------------------------------------------------------------------------
    for (int index{0}; index<pars.n_max+2; ++index)
    {
        // indices of monopole terms
        int SD_index = index_y + index*n_FH;

        // only monopole terms have derivative
        if(col==SD_index) // --> index+1 is component y_index
        {
            for (int irow{0}; irow<pars.n_max+2; ++irow)
            {
                int SD_row = index_y + irow*n_FH;
                f[SD_row+0] += bg.dysc_deta*homogeneous_matrix_th[irow+1][index+1];
            }
        }
    }

    //---------------------------------------------------------------------------
    // photon source and heating terms [most of the times these are ==0]
    //---------------------------------------------------------------------------
    // Homogeneous part
    //---------------------------------------------------------------------------
    // Background D^(0) vector (photon injection, BR and DC physics)
    f[index_theta_bg] += dD_vec_bg[0];
    f[index_mu_bg   ] += dD_vec_bg.back();

    //---------------------------------------------------------------------------
    // inhomogeneous part
    //---------------------------------------------------------------------------
    // Effects of D^(0) + D^(1) (photon injection, BR and DC physics)
    f[index_mu+0] += dD_vec.back();

    // perturbed heating term (if set)
    f[index_y+0] += dQ_vec[1];
    
    //---------------------------------------------------------------------------
    // add corrections to standard system
    //---------------------------------------------------------------------------
//    if(pars.corr_Theta)
//    {
//        // photon production term
//        f[index_theta+0] += dD_vec[0];
//
//        // correction to boosting term
//        if(col==index_v_b)
//        {
//            f[index_theta+1] += bg.dtau_deta*Db_vec_v[0]/3.0;
//
//            // correction to velocity equation to balance corresponding source
//            f[index_v_b] += bg.dtau_deta/bg.R*(0.0-4.0*Db_vec_v[0]);
//        }
//
//        else if(col==index_theta_bg)
//        {
//            double dDb_vec_v=(pars.Doppler_driving ? boost_matrix_th[0][0] : 0.0);
//
//            if(pars.Potential_driving) Db_vec_p=Mb_y00_th;
//            if(pars.Doppler_driving  ) Db_vec_v=Mb_y00_th;
//
//            f[index_theta+1] += dDb_vec_v*bg.dtau_deta*vt_b/3.0;
//
//            // correction to velocity equation to balance corresponding source
//            f[index_v_b] += 3.0*bg.dtau_deta/bg.R*(0.0-4.0*dDb_vec_v*vt_b/3.0);
//        }
//    }
        
    // remaining terms from potentials, Liouville and Thomson scattering
    add_Phidot_terms(f[index_phi], Db_vec_p, f);

    add_Liouville_jac_terms(kv, bg.eta, f, index_neutrino, n_neutrino, col);
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta, n_theta, col);
    add_Liouville_jac_terms(kv, bg.eta, f, index_theta_P, n_theta, col);

    add_Thomson_jac_terms(bg, f, 1,
                          index_v_b, index_theta, index_theta_P,
                          n_theta, col);
    
    for (int index{0}; index<pars.n_max+2; ++index)
    {
        int SD_index = index_y + index*n_FH;

        // normal propagation and Thomson terms
        add_Liouville_jac_terms(kv, bg.eta, f, SD_index, n_FH, col);
        add_Thomson_jac_terms_SD(bg.dtau_deta, state, f, SD_index, n_FH, col);
    }

    return;
}

//============================================================================//
// sources for LOS
//============================================================================//
double yn_aniso_system::get_j_00_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    j_source_update();

    if (req == T ) return j00_source_vec[0];
    if (req == y ) return j00_source_vec[1];
    if (req == r1) return j00_source_vec[2];
    if (req == r2) return j00_source_vec[3];
    if (req == r3) return j00_source_vec[4];
    if (req == r4) return j00_source_vec[5];
    if (req == r5) return j00_source_vec[6];
    if (req == mu) return j00_source_vec[7];
    
    return 0.0;
}

double yn_aniso_system::get_j_10_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    j_source_update();

    if (req == T ) return j10_source_vec[0];
    if (req == y ) return j10_source_vec[1];
    if (req == r1) return j10_source_vec[2];
    if (req == r2) return j10_source_vec[3];
    if (req == r3) return j10_source_vec[4];
    if (req == r4) return j10_source_vec[5];
    if (req == r5) return j10_source_vec[6];
    if (req == mu) return j10_source_vec[7];
    
    return 0.0;
}

double yn_aniso_system::get_j_20_source(PS_request req)
{
    if (req == E) return 0.0;

    algebraic_update(_state.z, &_state.y[0], -1);
    SD_vector_update(_state.z, &_state.y[0], -1);
    j_source_update();

    if (req == T ) return j20_source_vec[0];
    if (req == y ) return j20_source_vec[1];
    if (req == r1) return j20_source_vec[2];
    if (req == r2) return j20_source_vec[3];
    if (req == r3) return j20_source_vec[4];
    if (req == r4) return j20_source_vec[5];
    if (req == r5) return j20_source_vec[6];
    if (req == mu) return j20_source_vec[7];
    
    return 0.0;
}

double yn_aniso_system::get_j_22_source(PS_request req)
{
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
