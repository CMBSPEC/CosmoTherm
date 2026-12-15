// Author: Jens Chluba
// Contributors: Tom Kite and Sara Evangelista

//==================================================================================================
// Info for 'Greens' and 'visibility' runmodes and
// for passing on the data about cosmology and input parameters
//==================================================================================================

#include "global_variables.h"

//==================================================================================================
void batch_info::check()
{
    if(pcallid!="" && pname!="" && pvals.size()==0)
    {
        if(pmin>=pmax)
            throw_error("batch_info::check()", "check parameter pmin < pmax", 1);
       
        if(logscaling && (pmin==0.0 || pmax==0.0) )
            throw_error("batch_info::check()", "pmin & pmax should be != 0", 1);

        if(np<=0)
            throw_error("batch_info::check()", "np > 0", 1);
    }
}

//==================================================================================================
Greens_info::Greens_info()
{
    nz=0;                    // 400 was the setting for Greens paper
    zup =5.0e+6;             // this was the original setting;
    zlow=1.0e+3;             // this was the original setting;
    zend=200.0;              // this was the original setting;
    Drho_rho=1.0e-5;
}

void Greens_info::show() const
{
    cout << " nz = " << nz << endl;
    cout << " zlow= " << scientific << zlow
         << " zup " << zup << " zend= " << zend << endl;
    cout << " Drho_rho = " << scientific << Drho_rho << endl;
}
//==================================================================================================

Visibility_info::Visibility_info() : Greens_info()
{
    scenario="delta-z";
}

void Visibility_info::show() const
{
    cout << " scenario = " << scenario << endl;
    Greens_info::show();
}
//==================================================================================================

//==================================================================================================
FH_info::FH_info()
{
    ode_def = "aniso_system";
    heating_mode = "no_heating";
    source_mode = "no_source";
    xc_treatment = "xc_dc";
    correct_gauge_xc = true;
    M_treatment = "analytical";

    yn_max = 0;
    initial_distortion = false;
    
    model="delta";
    beta =0.0; zstart=0.0;

    normalize_Dlnrho=0;
    perturbed_heating=perturbed_therm_em=perturbed_therm_sc=1;
    Potential_driving=Doppler_driving=1;
    calc_corrs=kinematic_corrs=1;
    include_pol=1;

    Drho_rho = z_heat = relative_width_heat = 0.0;

    m_dp = 0.0; eps_dp = 0.0; gamma_dp = 0.0; Drho_rho_d = 0.0; zcon_crit = 0.0; zcon = 0.0; Xe_evol = 1; // variables for p-dp conversion in FH
    
    fdm = 0.0; Gamma_X=1.0;

    ell_max_neutrino = ell_max_theta = ell_max_FH = 5;
    delta_e_model="none";
    p_max_moments=0;
    include_DXe=0;

    zeta_r=Deta_r=0.0;
    tau_r=sigma_r=0.0;
    Deta_r_rs=0.0;
    gamma=0.0;

    ksing = 0.0;
    kmin=1.0e-4; kmax=1.0e+0;
    zs = ze = zc = 0.0;
    kpts = zpts = 0;
    pert_mode="adiabatic";
    PS_tight_coupling=0; // COMMENT: it very important to set default values! [JC]
    r=nT=0;
    PS_model="LCDM";
    // Match the native LCDM_PS and M1_PS model defaults when runfile keys are absent.
    k0=0.002; A0=2.4e-9; nS=0.96; nrun=0.0;
    kp=1.0e+2; Ap=1.0e-5; np=2.0; kc=1.0e+3;
    PSM=nullptr;
    fNL=0;

    damping_lmax=0;
    use_TC_approx=0;
    TDB_tag="";
    dissipation_mode="anisotropic";
    HH=NULL;
    
    screen_print = state_file = spectrum_file = power_spectrum_file = 0;
}

void FH_info::init_PS()
{
    if(PS_model=="LCDM") PSM=new LCDM_PS(k0, A0, nS, nrun);
    else if(PS_model=="M1") PSM=new M1_PS(kp, Ap, np, kc);
    else if(PS_model=="Box") PSM=new Box_PS();
    else if(PS_model=="LCDM+M1")
    { PSM=new Multiple_PS({new LCDM_PS(k0, A0, nS, nrun), new M1_PS(kp, Ap, np, kc)}); }
    else if(PS_model=="LCDM+Box")
    { PSM=new Multiple_PS({new LCDM_PS(k0, A0, nS, nrun), new Box_PS}); }
    else if(PS_model=="fNL2+LCDM") throw_error("FH_info", "fNL2+LCDM is not allowed...", 6);
    else if(PS_model=="fNL2+M1")
    { PSM=new NG_PS(new M1_PS(kp, Ap, np, kc), fNL); }
    else if(PS_model=="fNL2+Box")
    { PSM=new NG_PS(new Box_PS, fNL); }
    else throw_error("FH_info", "PS model unknown", 10);
}

void FH_info::show() const
{
    cout << " ODE: " << ode_def << endl
         << " yn_max: " << yn_max << endl
         << " Heating: " << heating_mode << endl
         << " Source : " << source_mode << endl
         << " Initial distortion : " << initial_distortion << endl;

    cout << " normalize_Dlnrho  : " << normalize_Dlnrho << endl;
    cout << " perturbed heating : " << perturbed_heating << endl;
    cout << " perturbed therm em: " << perturbed_therm_em << endl;
    cout << " perturbed therm sc: " << perturbed_therm_sc << endl;
    cout << " Potential driving : " << Potential_driving << endl;
    cout << " Doppler driving   : " << Doppler_driving << endl;
    cout << " compute delta var : " << calc_corrs << endl;
    cout << " kinematic corrs   : " << kinematic_corrs << endl;

    cout << " correct gauge xc  : " << correct_gauge_xc << endl;
    cout << " xc treatment      : " << xc_treatment << endl;
    cout << " M treatment       : " << M_treatment << endl;
    cout << " include_pol       : " << include_pol << endl;

    cout << " T injection model : " << model << endl
         << " T injection beta  : " << beta  << "\t injection zstart = " << zstart << endl;
    
    cout  << " m_dp: " << m_dp << "\t"
          << "eps_dp: " << eps_dp << "\t"
          << "gamma_dp: " << gamma_dp << "\t"
          << "Drho_rho_d: " << Drho_rho_d << "\t"
          << "Xe_evol: " << Xe_evol << "\t"
          << "zcon: " << zcon << endl;

    cout << " Drho_rho: " << Drho_rho << "\t"
         << "z_heat: " << z_heat << "\t"
         << "relative_width_heat: " << relative_width_heat << endl;

    cout << " fdm: " << fdm << "\t"
         << "Gamma_X: " << Gamma_X << endl;

    cout << " ell_max_neutrino: " << ell_max_neutrino << "\t"
         << "ell_max_theta: " << ell_max_theta << "\t"
         << "ell_max_FH: " << ell_max_FH << endl;
    
    cout << " delta_e_model: " << delta_e_model << endl;
    cout << " stat_model   : " << stat_model << endl;
    cout << " moment_model : " << moment_model << endl;
    cout << " p_max for electron moments: " << p_max_moments << endl;
    cout << " include DXe  : " << include_DXe << endl;
    cout << " zeta_r = " << zeta_r << " Deta_r = " << Deta_r << endl;
    cout << " tau_r  = " << tau_r << " sigma_r = " << sigma_r << endl;
    cout << " Deta_r_rs  = " << Deta_r_rs << endl;
    cout << " gamma  = " << gamma << endl;

    cout << " ksing: " << ksing << "\t"
         << "kmin: " << kmin << "\t"
         << "kmax: " << kmax << endl;

    cout << " zs: " << zs << "\t"
         << "ze: " << ze << "\t"
         << "zc: " << zc << " (critical redshift if set) "<< endl;

    cout << " kpts: " << kpts << "\t"
         << "zpts: " << zpts << endl;

    cout << " pert_mode: " << pert_mode << endl;
    cout << " r: " << r << "\t" << "nT: " << nT << endl;
    
    cout << " PS_model: " << PS_model << endl;
    cout << " k0: " << k0 << "\t" << "A0: " << A0 << "\t" << "nS: " << nS << "\t" << "nrun: " << nrun << endl;
    cout << " kp: " << kp << "\t" << "Ap: " << Ap << "\t" << "np: " << np << "\t" << "kc: " << kc << endl;
    cout << " fNL: " << fNL << endl;
    
    cout << " damping_lmax : " << damping_lmax << endl;
    cout << " use_TC_approx: " << use_TC_approx << endl;
    cout << " dissipation mode: " << dissipation_mode << endl;

    cout << " screen_print: " << screen_print << "\t"
         << "state_file: " << state_file << "\t"
         << "spectrum_file: " << spectrum_file << "\t"
         << "power_spectrum_file: " << power_spectrum_file << endl;
    
    if(custom_outputs.size()>0)
    {
        cout << " custom outputs: ";
        for(int c=0; c<(int)custom_outputs.size(); c++)
            cout << custom_outputs[c] << " ";
        cout << endl;
    }
    else cout << " custom outputs: none" << endl;
}
//==================================================================================================


Parameters_from_initfile::Parameters_from_initfile()
{
    runmode="default";
    path="./outputs/"; addname=".dat";
    parameter_file="";
    verbosity=0;
    
    
}

void Parameters_from_initfile::show() const
{
    cout << " Parameters_from_initfile: " << endl;
    cout << " runmode= " << runmode << endl;
    cout << " path= " << path << " addname= " << addname << endl;
    cout << " parameter_file= " << parameter_file << endl;
    cout << " verbosity= " << verbosity << endl;

    if(runmode=="Greens")
    {
        cout << " Greens function setup: " << endl;
        Greens.show();
    }
    else if(runmode=="visibility")
    {
        cout << " Visibility setup: " << endl;
        Vis.show();
    }
}

//==================================================================================================
//==================================================================================================
