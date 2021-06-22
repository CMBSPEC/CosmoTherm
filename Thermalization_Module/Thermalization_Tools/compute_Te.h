//==================================================================================================
//
// Purpose: compute integrals Gij and Ik as well as the Compton equilibrium electron temperature
//
//==================================================================================================
//
// Author: Jens Chluba
// first implementation: June  2011
// last modification   : Nov   2017
//
//==================================================================================================
// Nov 8 2017: added linearized version for BR + DC emission integral

#ifndef COMPUTE_TE_H
#define COMPUTE_TE_H

//==================================================================================================
void compute_Te_eq_and_Integrals(const vector<double> &xarr,
                                 const vector<double> &yarr,
                                 double Tg,
                                 double &G21, double &DG21,
                                 double &G31, double &DG31,
                                 double &I4, double &DI4, double &Teq, int buf);

void compute_DGi_Integrals(const vector<double> &xarr,
                           const vector<double> &yarr,
                           const vector<double> &Int_wx3,
                           double &G31, double &DG31,
                           double &G21, double &DG21, int buf);

void compute_Te_eq_and_Integrals(const vector<double> &xarr,
                                 const vector<double> &yarr,
                                 const vector<double> &Int_wx3,
                                 const vector<double> &xi_x,
                                 double Tg, double &G31, double &DG31, double &DG21,
                                 double &I4, double &DI4, double &Teq, int buf);

void compute_TDC_BR_Integrals(const vector<double> &xarr, 
                              const vector<double> &yarr,
                              const vector<double> &exp_mx,
                              const vector<double> &n_plx,
                              const vector<double> &K_x,
                              double Tg, double Te, 
                              double &drho_dtau, 
                              double &drho_dtau_drho_e, int buf);

void compute_TDC_BR_C_Integrals(const vector<double> &xarr, 
                                const vector<double> &yarr,
                                const vector<double> &exp_mx,
                                const vector<double> &n_plx,
                                const vector<double> &K_x,
                                double Tg, double Te, 
                                double &drho_dtau, int buf);

////==================================================================================================
//// 
//// Compute numerical derivative with respect to rho
////
////==================================================================================================
//double compute_TDC_BR(const vector<double> &xarr, 
//                      const vector<double> &yarr,
//                      double phi, const vars_PDE_def &DEF);
//
//double compute_TDC_BR(const vector<double> &xarr, 
//                      const vector<double> &yarr,
//                      const vector<double> &Int_w,
//                      double phi, const vars_PDE_def &DEF);
//
//double compute_TDC_BR_drho(const vector<double> &xarr, 
//                           const vector<double> &yarr,
//                           const vars_PDE_def &DEF);
//
//double compute_TDC_BR_drho(const vector<double> &xarr, 
//                           const vector<double> &yarr,
//                           const vector<double> &Int_w,
//                           const vars_PDE_def &DEF);
//
//void compute_TDC_BR_drho(const vector<double> &xarr, 
//                         const vector<double> &yarr,
//                         const vars_PDE_def &DEF,
//                         double &HDCBR, double &dHDCBR_drho);
//
////==================================================================================================
//// emission integral derivative with respect to rho assuming (rho - 1) << 1
////==================================================================================================
//double compute_TDC_BR_drho_linearized(const vector<double> &xarr,
//                                      const vector<double> &yarr,
//                                      const vector<double> &Int_w,
//                                      const vars_PDE_def &DEF);
#endif
//==================================================================================================
//==================================================================================================




