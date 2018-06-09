//========================================================================================
// Authors: Jens Chluba & Andrea Ravenni
//========================================================================================
#ifndef EVALODE_PERTURBED_H
#define EVALODE_PERTURBED_H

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
