//==================================================================================================
//
// Routines to compute e-p Bremsstrahlung Gaunt-factors. These routines contrain different 
// approximations. Precise Gaunt-factors are based on Itoh et al. (2001)
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: November 2002
// last modification: June 2011
//
//==================================================================================================

#ifndef BREMSSTRAHLUNG_H
#define BREMSSTRAHLUNG_H

#define ZETA 1.78107
#define ALP_RY 2.6625677e-5
#define LOG10 2.3025850929940456840

//==================================================================================================
//
// simple approximations according to Burigana and Hu
//
//==================================================================================================
double Gaunt_nr(int Z, double xe, double Theta_e);
double Gaunt_nr_app_Hu(double xe);

//==================================================================================================
//
// Gaunt factors according to Itoh et al. (2001)
//
//==================================================================================================
void Set_Zmax(int Zm);
double Gaunt_nr_Itoh(int Z, double xe, double Theta_e);


//==================================================================================================
//
// Bremsstrahlung class. This class avoids time-consuming evaluation of sums
//
//==================================================================================================
class Bremsstrahlung
{
private:
    int i, j, l, np, nupp;
    long unsigned int iloc;
    int Taylor_order, mflag;
    double Theact, Theact_arr, xeact;
    double xlow, xupp;
    double xfac;
    double rerr;

    //==============================================================================================
    // for Bremsstrahlung (only for Z= 1, 2, 3)
    //==============================================================================================
    int Zmax, Zact;
    double r;
    double Gval[4][11], Uval[11];
    double dGval, ddGval, dddGval;
    double dUval, ddUval, dddUval;

    double **dg_dx, **dg_dTh, **ddg_dxdTh, **ddg_ddx, **ddg_ddTh;
    double **dddg_dddx, **dddg_dddTh, **dddg_ddxdTh, **dddg_dxddTh;

    void init(double pmin, double pmax); 
    void update_Gvals(double Theta_e);
    void update_Uvals(double xe);

    void locate(double xx[], unsigned long n, double x, unsigned long *jlo);
    void calc_g_derivs(int Z, int l);
    void update_g_arrays(double Theta_e);

    //==============================================================================================
    // for Bremsstrahlung
    //==============================================================================================
    double ThetatoT(double Theta_e){return Theta_e/1.686380e-10;} 
    double Gamma_Itoh(int Z, double Theta_e){ return (log10(Z*Z*ALP_RY/Theta_e)+0.5)/2.5;}
    double Gamma_Itoh_dTheta_e(double Theta_e){ return -1.0/(LOG10*Theta_e*2.5);}
    double Gamma_Itoh_ddTheta_e(double Theta_e){ return 1.0/(LOG10*Theta_e*Theta_e*2.5);}
    double Gamma_Itoh_dddTheta_e(double Theta_e){ return -2.0/(LOG10*Theta_e*Theta_e*Theta_e*2.5);}
    double U_Itoh(double xe){ return (log10(xe)+1.5)/2.5; }
    double U_Itoh_dxe(double xe){ return 1.0/(LOG10*xe*2.5); }
    double U_Itoh_ddxe(double xe){ return -1.0/(LOG10*xe*xe*2.5); }
    double U_Itoh_dddxe(double xe){ return 2.0/(LOG10*xe*xe*xe*2.5); }
    double t_Itoh(double Theta_e){ return (log10(ThetatoT(Theta_e))+7.25)/1.25;}

public:
    //==============================================================================================
    // note: x=h nu/ kB Te
    //==============================================================================================
    double *x, **g;
    
    void init(int Zm, double Theta_e); 
    void reinit(int Zm, double Theta_e);

    //==============================================================================================
    // Konstructors and Destructors
    //==============================================================================================
    Bremsstrahlung();
    Bremsstrahlung(int Zm, double Theta_e, int npts, double xmin, double xmax, 
                   double relerr, int order, int messflag);
    
    ~Bremsstrahlung();
    
    //==============================================================================================
    double Get_Th_e(){return Theact;}
    double Get_n_update(){return nupp;}
    void Set_Th_e(double Theta_e){ Theact=Theta_e; update_Gvals(Theact); return;}
    void Set_Z(int Z);

    //==============================================================================================
    // different Gaunt-factors
    //==============================================================================================
    double Gaunt_nr_Itoh(int Z, double xe, double Theta_e)
    { Set_Z(Z); return Gaunt_nr_Itoh(xe, Theta_e);}
    
    double Gaunt_nr_Itoh_interpol(int Z, double xe, double Theta_e);
    
    double Gaunt_nr_Itoh_interpol(int Z, double xe, double Theta_e, double *dr)
	{ Set_Z(Z); return Gaunt_nr_Itoh_interpol(xe, Theta_e, dr);}
    
    double Gaunt_nr_app(int Z, double xe, double Theta_e)
    { Set_Z(Z); return Gaunt_nr_app(xe, Theta_e);}
    
    double Gaunt_nr_app_Hu(int Z, double xe, double Theta_e)
    {return Gaunt_nr_app_Hu(xe, Theta_e);}

    //==============================================================================================
    // to use these function Z has to be set seperatelly!
    //==============================================================================================
    double Gaunt_nr_Itoh(double xe, double Theta_e);
    double Gaunt_nr_Itoh_dxe(double xe, double Theta_e);
    double Gaunt_nr_Itoh_dTheta_e(double xe, double Theta_e);
    double Gaunt_nr_Itoh_interpol(double xe, double Theta_e, double *dr);
    double Gaunt_nr_app(double xe, double Theta_e);
    double Gaunt_nr_app_Hu(double xe, double Theta_e);
};
//==================================================================================================

#endif
//==================================================================================================
//==================================================================================================
