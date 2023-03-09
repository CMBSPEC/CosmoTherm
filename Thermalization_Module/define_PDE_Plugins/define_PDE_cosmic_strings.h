//==================================================================================================
//
// cosmic string injection (heating mode = 9)
//
//==================================================================================================
class Cosmic_String_pars
{
private:
    
    double omega_c_coef;

public:

    // input parameters
    double Gmu;
    double cur;
    double alpha;
    double gamma_grav;
    double gamma_gamma;
    bool add_matter_CS;
    bool ion_exc_heat;
    double beta;

    // derived parameters
    double crit_cur;
    double gamma_tot;
    double zeta_rho_CS;
    double zeta_N_CS;

    Cosmic_String_pars()
    {
        Gmu=0.0;
        cur=0.0;
        alpha=0.0;
        beta=0.1;
        gamma_grav=0.0;
        gamma_gamma=0.0;
        add_matter_CS=0;
        ion_exc_heat=0;
    }
    
    ~Cosmic_String_pars(){}
    
    void set_params(double Gmu, double cur, double alpha,
                    double gamma_grav, double gamma_gamma,
                    bool add_matter_CS, bool ion_exc_heat);
    void set_params();

    void create_sstring(std::ostringstream &str) const
    {
        str << " cosmic-string: input parameters:" << endl;
        str << " cosmic-string: Gmu = " << Gmu << endl;
        str << " cosmic-string: cur = " << cur << endl;
        str << " cosmic-string: alpha = " << alpha << endl;
        str << " cosmic-string: gamma_grav = " << gamma_grav << endl;
        str << " cosmic-string: gamma_gamma = " << gamma_gamma << endl;
        str << " cosmic-string: add_matter_CS = " << add_matter_CS << endl;
        str << " cosmic-string: ion_exc_heat = " << ion_exc_heat << endl;
        str << " cosmic-string: derived parameters:" << endl;
        str << " cosmic-string: crit_cur = " << crit_cur << endl;
        str << " cosmic-string: gamma_tot = " << gamma_tot << endl;
        str << " cosmic-string: zeta_rho_CS = " << zeta_rho_CS << endl;
        str << " cosmic-string: zeta_N_CS = " << zeta_N_CS << endl;
    }
    
    void show()
    { std::ostringstream str; create_sstring(str); cout << str.str() << endl; }
    
    double omega_c(double t_GeV) const { return omega_c_coef/t_GeV; }
};

//==================================================================================================
//==================================================================================================
