//========================================================================================
// Authors: Jens Chluba & Andrea Ravenni
//========================================================================================
#ifndef EVALODE_PERTURBED_H
#define EVALODE_PERTURBED_H

//========================================================================================
// Saha solutions
//========================================================================================
double SahaBoltz_Xe_HeI(double T, double fHe, double Xe, double NH);
double SahaBoltz_Xe_HI(double T, double fHe, double Xe, double NH);

//========================================================================================
// evaluation of Recfast-system
//========================================================================================
void evaluate_Recfast_System(double z, double Hz, double NH, double fHe, double TR,
                             double y[], double fvec[], int n);

void evaluate_Recfast_System_dyi(int col, double z, double Hz,
                                 double NH, double fHe, double TR,
                                 double y[], double fvec[], int n);

void evaluate_Recfast_System_perturbed(double z, double Hz, double NH, double fHe, double TR,
                                       double delta_b, double delta_g,
                                       double y[], double fvec[], int n);

#endif
//========================================================================================
//========================================================================================
