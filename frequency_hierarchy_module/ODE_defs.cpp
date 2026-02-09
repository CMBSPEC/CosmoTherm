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
#include "ODE_defs_aniso.hpp"
#include "ODE_defs_aniso_deltae.hpp"

#include <boost/math/special_functions/bessel.hpp>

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
}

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
// modelling of pre-loaded recombination history changes DNe_Ne
//============================================================================//
recombination_sig2b::recombination_sig2b()
{}

recombination_sig2b::~recombination_sig2b()
{ clear(); }

void recombination_sig2b::clear()
{
    for(int i=0; i<(int)spline_index.size(); i++)
        free_spline_JC(spline_index[i], "recombination_sig2b::~recombination_sig2b");
        
    spline_index.clear();
    sig2b_vals.clear();
}

//============================================================================//
void recombination_sig2b::initialise()
{
    clear();

    vector<double> zvals;
    vector<vector<double> > DNe_Ne_database;

    string path="./frequency_hierarchy_module/Ne-models/";
    string DXe_Xe_file=path+"DXeXe-database-LCDM.dat";
    string line;

    // import data
    ifstream ifile(DXe_Xe_file.c_str());
    
    // sig2b values
    getline(ifile, line); // skip header
    getline(ifile, line);
    istringstream ss(line);
    
    double dum;
    while(ss >> dum) sig2b_vals.push_back(dum);
    
    // redshift and DX_X values
    getline(ifile, line); // skip header
    do{
        getline(ifile, line);
        istringstream ss(line);

        if(ss >> dum)
        {
            zvals.push_back(log(dum));
            
            vector<double> dum_v;
            while(ss >> dum) dum_v.push_back(dum);
            
            DNe_Ne_database.push_back(dum_v);
        }
    }
    while(ifile.eof()==0);
    
    // setup splines in z for given sigma
    vector<double> dum_v(zvals.size());
    for(int is=0; is<(int)DNe_Ne_database.size(); is++)
    {
        for(int iz=0; iz<(int)zvals.size(); iz++) dum_v[iz]=DNe_Ne_database[iz][is];
        
        spline_index.push_back(calc_spline_coeffies_JC((int)zvals.size(), &zvals[0], &dum_v[0],
                                                       "recombination_sig2b::Ne_model"));
    }
    
    return;
}

//============================================================================//
double recombination_sig2b::eval_spline(const double& z, int is)
{
    int index=spline_index[is];
    double lzmax=Get_xmax_spline(index, "recombination_sig2b::eval_spline");
    double lzmin=Get_xmin_spline(index, "recombination_sig2b::eval_spline");
    double lz=min(max(log(z), lzmin*1.00001), lzmax/1.00001);

    return calc_spline_JC(lz, index);
}

double recombination_sig2b::DNe_Ne(const double z, const double sigb)
{
    // if not setup --> DX/X=0
    if(sig2b_vals.size()==0) return 0.0;
    
    double sig2b=sigb*sigb;
    if(sig2b<0.0 || sig2b>sig2b_vals.back())
        throw_error("recombination_sig2b::DNe_Ne", "sigma2b outside of range...", 2);

    if(sig2b<=sig2b_vals[0]) // assume linear scaling at small sigmab
        return eval_spline(z, 0)*sig2b/sig2b_vals[0];

    int npol=4, isig=get_start_index_interpol(sig2b, sig2b_vals, npol);
    vector<double> yval(npol+1);
    
    for(int i=0; i<=npol; i++) // create array over sigma values
        yval[i]=eval_spline(z, isig+i);
        
    double y, dy;
    polint_JC(&sig2b_vals[isig], &yval[0], npol+1, sig2b, npol, &y, &dy);

    return y;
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
    if(pars.delta_e_model=="tau_c-power")
    {
        double zn=1100.0;
        double Gamma_fac=Gamma/cosm.dtau_deta(zn);
        bg.tauc  =pars.tau_r * Gamma_fac * pow((1.0+z)/zn, pars.gamma);
        bg.sigmae=pars.sigma_r;
        bg.zetae =bg.tauc*bg.sigmae*bg.sigmae;
    }
    else if(pars.delta_e_model=="tau_c-sigma_e")
    {
        double tau_n=cosm.dtau_deta(1100.0)*cosm.r_s(1100.0);
        
        // Model A in Fig. 18 of paper
        //bg.tauc  =pars.tau_r * tau_s/tau_n;
        
        // Model B in Fig. 18 of paper
        //bg.tauc  =pars.tau_r * tau_s/tau_n /(1.0+pow((1.0+z)/1200.0, 2));
        
        bg.tauc  =pars.tau_r * tau_s/tau_n * pow((1.0+z)/1100.0, -0.5);

        // M1 high-z
        //bg.tauc  =pars.tau_r * tau_s/tau_n /(1.0+pow((1.0+z)/1200.0, 1));
        //bg.tauc  =pars.tau_r * tau_s/tau_n /(1.0+pow((1.0+z)/1200.0, 2));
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
    else if(pars.delta_e_model=="tau_c-sigma_e-const")
    {
        bg.tauc  =pars.tau_r;
        bg.sigmae=pars.sigma_r;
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
// common algebraic update
//============================================================================//
void algebraic_update_FH(double z, double kv, bg_quantities &bg, pert_vars &pv,
                         int index_phi, int index_delta_dm, int index_delta_b,
                         int index_v_b, int index_theta, int index_neutrino,
                         double* state, int col)
{
    pv.dpsi = 0.0;

    if(col<0)
    {
        double phi      = state[index_phi];
        double delta_dm = state[index_delta_dm];
        double delta_b  = state[index_delta_b];
        double neut_0   = state[index_neutrino+0];
        double neut_2   = state[index_neutrino+2];
        double theta_0  = state[index_theta+0];
        double theta_2  = state[index_theta+2];

        pv.del_rho_m0 = bg.rho_dm*delta_dm + bg.rho_b*delta_b;
        pv.del_rho_r0 = bg.rho_g*theta_0 + bg.rho_Nu*neut_0;
        pv.del_rho_r2 = bg.rho_g*theta_2 + bg.rho_Nu*neut_2;

        pv.psi = -8.0*bg.kappa/kv/kv*pv.del_rho_r2 - phi;
    }
    else if(col==index_phi)
    {
        pv.dpsi = -1.0;
    }
    else if(col==index_theta+2)
    {
        pv.dpsi = -8.0*bg.kappa/kv/kv*bg.rho_g;
    }
    else if(col==index_neutrino+2)
    {
        pv.dpsi = -8.0*bg.kappa/kv/kv*bg.rho_Nu;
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
// for SD, the velocity contribution is dealt with separately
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
// Liouville terms for tensors
//============================================================================//
double kappa_ellms(int l, int m, int s)
{ return l<m ? 0 : sqrt( 1.0*(l*l-m*m)*(l*l-s*s)/(1.0*l*l) ); }

void add_Liouville_terms_tensor(double kv, double eta,
                                double *state, double *f,
                                int index, int n_ell, int m, int s)
{
    // kv == wavenumber of mode
    int l=m;
    f[index+l-m] += -kv*kappa_ellms(l+1, m, s)*state[index+l-m+1]/(2.0*l+1.0);

    for(int l=m+1; l<n_ell-1+m; l++)
        f[index+l-m] += kv*(kappa_ellms(l  , m, s)*state[index+l-m-1]
                           -kappa_ellms(l+1, m, s)*state[index+l-m+1])/(2.0*l+1.0);
    
    l=n_ell-1+m; // == lmax
    //f[index+l-m] += kv*state[index+l-m-1]-(1.0+l)/eta*state[index+l-m];

    double flp1=(2.0*l+1)*state[index+l-m]/kv/eta-state[index+l-m-1];
    f[index+l-m] += kv*(kappa_ellms(l  , m, s)*state[index+l-m-1]
                       -kappa_ellms(l+1, m, s)*flp1)/(2.0*l+1.0);
    
    return;
}

void add_Liouville_jac_terms_tensor(double kv, double eta, double *f,
                                    int index, int n_ell, int m, int s,
                                    int col)
{
    // kv == wavenumber of mode
    // index == monopole index for relevent species
    int ell=col-index+m;
    
    int l=m+1;
    if(ell==m+1) f[index+l-m] += -kv*kappa_ellms(l+1, m, s)/(2.0*l+1.0);

    l=ell+1;
    if(l>m && l<n_ell-1) f[index+l-m] += kv*kappa_ellms(l  , m, s)/(2.0*l+1.0);
    
    l=ell-1;
    if(l>m && l<n_ell-1) f[index+l-m] +=-kv*kappa_ellms(l+1, m, s)/(2.0*l+1.0);
    
    l=n_ell-1; // == lmax
    //if(ell==l-1) f[index+l-m] += kv;
    //if(ell==l  ) f[index+l-m] += -(1.0+l)/eta;

    if(ell==l-1) f[index+l-m] += kv*(kappa_ellms(l, m, s)+kappa_ellms(l+1, m, s))/(2.0*l+1.0); // ~ kv
    if(ell==l)   f[index+l-m] += -kappa_ellms(l+1, m, s)/eta;

    return;
}

//============================================================================//
// Thomson scattering terms
//============================================================================//
void add_Thomson_terms_tensor(const bg_quantities &bg, double *state,
                              double *f, int n_TEB, int index_h,
                              int index_theta_T, int index_theta_E, int index_theta_B)
{
    // diagonal removal
    for(int i=0; i<n_TEB; i++)
    {
        f[index_theta_T+i] += -bg.dtau_deta*state[index_theta_T+i];
        f[index_theta_E+i] += -bg.dtau_deta*state[index_theta_E+i];
        f[index_theta_B+i] += -bg.dtau_deta*state[index_theta_B+i];
    }
    
    // sources for T & E
    double P2=0.1*(state[index_theta_T]-sqrt(6.0)*state[index_theta_E]);
    f[index_theta_T]+=            bg.dtau_deta*P2-state[index_h+1];
    f[index_theta_E]+= -sqrt(6.0)*bg.dtau_deta*P2;

    return;
}

void add_Thomson_jac_terms_tensor(const bg_quantities &bg, double *f,
                                  int n_TEB, int index_h,
                                  int index_theta_T, int index_theta_E, int index_theta_B,
                                  int col)
{
    int iT=col-index_theta_T;
    int iE=col-index_theta_E;
    int iB=col-index_theta_B;
    
    if(iT>=0 && iT<n_TEB) f[index_theta_T+iT] += -bg.dtau_deta;
    if(iE>=0 && iE<n_TEB) f[index_theta_E+iE] += -bg.dtau_deta;
    if(iB>=0 && iB<n_TEB) f[index_theta_B+iB] += -bg.dtau_deta;

    if(col==index_h+1) f[index_theta_T]+=-1.0;
    
    double dP2=0.0;
    if(iT==0) dP2= 0.1;
    if(iE==0) dP2=-0.1*sqrt(6.0);
    
    f[index_theta_T]+=           bg.dtau_deta*dP2;
    f[index_theta_E]+=-sqrt(6.0)*bg.dtau_deta*dP2;
    
    return;
}

//============================================================================//
//============================================================================//
