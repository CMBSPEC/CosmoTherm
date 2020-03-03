//========================================================================================
// Author: Jens Chluba
// First implementation: Jan 2020
//----------------------------------------------------------------------------------------
// routines for Lyman-continuum escape problem
//========================================================================================
double xc_func(double T){ return 157801.0/T; }

double beta1s_H_func(double T)
{
    double xc=xc_func(T);
    return 6.27372e+09*exp(-xc)/xc;   // very good approximation to full result!
}

double alpha_1s_H_func(double T)
{ return beta1s_H_func(T)*SahaBoltz(2.0, 1.0, 1.0, xc_func(T)*RF_kBoltz*T, T); }

double s_1s_H(double N1s, double Ne, double Np, double T)
{ return N1s / (Ne*Np*SahaBoltz(2.0, 1.0, 1.0, xc_func(T)*RF_kBoltz*T, T)); }

double tau_Lyc(double N1s, double Ne, double Nc, double T, double Hz)
{
    double xc=xc_func(T);
    double Neq=Ne*Nc*SahaBoltz(2.0, 1.0, 1.0, xc*RF_kBoltz*T, T);
    double s_1s=N1s/Neq, exp_c=exp(-xc);
    
    return Neq/Hz/xc * (s_1s-exp_c) * 1.89205e-13;  // 1.89205e-13 == c sig_c in m^3 / sec
}

void add_Lyc_net_rate(double NH, double N1s, double Ne, double Np,
                      double T, double z, double H, double &f_1s)
{
    double DR1s=(Ne*Np*alpha_1s_H_func(T)-beta1s_H_func(T)*N1s)/NH;
    double tau_Lyc=tau_Lyc_H(N1s, Ne, Np, T, H);
    double P_Lyc=(1.0-exp(-tau_Lyc))/(1.0+tau_Lyc);
    f_1s+=P_Lyc*DR1s/((1.0+z)*H);

    return;
}

void add_Lyc_feedback(double CLyc,
                      double NH, double N1s, double Ne, double Np,
                      double T, double z, double Hz, double &f_1s)
{
    double xc=xc_func(T);
    double s1s=s_1s_H(N1s, Ne, Np, T);
    if(s1s<=0.0) return;
    double Dnem=exp(-xc)*(1.0-s1s)/s1s;
    f_1s+= - CLyc*N1s/NH*Dnem/((1.0+z)*Hz);

    return;
}

//========================================================================================
//========================================================================================
