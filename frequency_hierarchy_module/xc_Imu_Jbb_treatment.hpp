//============================================================================//
//
// class for treating xc, Imu and Jbb treatment
//
//============================================================================//
// Authors       : Sara Evangelista and Jens Chluba
// Implementation: Sept - Dec 2024
//============================================================================//

#ifndef XC_IMU_JBB_TREATMENT_H
#define XC_IMU_JBB_TREATMENT_H

#include "Cosmos.h"
#include "routines.h"
#include "Integration_routines.h"
#include <string>
#include <list>
#include <fstream>

class xc_Imu_Jbb_treatment
{
private:
    int spline_mem_lnJbb, spline_mem_dlnJbb_dz, spline_mem_Imu;

    string pre_selection;

    double Theta_CMB_0;
    double Theta_CMB(double z);

public:

    struct local_response
    {
        double temperature; // d ln(x_c) / d ln(T), at fixed ion density
        double ions;        // d ln(x_c) / d ln(n_i), at fixed temperature
    };

    void init(Cosmos &cosm, string selection="xc_dc");
    xc_Imu_Jbb_treatment();
    xc_Imu_Jbb_treatment(Cosmos &cosm, string selection="xc_dc");
    ~xc_Imu_Jbb_treatment();

    // critical frequencies
    static bool is_dc_br_treatment(const string& selection);
    double get_x_dc(double z);
    double get_x_dc_rel(double z);
    double get_x_br(double z);
    double get_x_dcbr(double z, bool relativistic=0);
    double get_x_crit(double z, string selection);
    double get_x_crit(double z);
    local_response get_x_crit_response(double z);

    // functions provided by class
    double get_lnJbb(double z);
    double get_dlnJbb_dz(double z);
    double get_Jbb(double z);
    double get_Imu(double z);

    // output functions
    void output_Jbb(string filename);
    void output_dlnJbb_dz(string filename);
    void output_all_info(string filename);
};

#endif
//============================================================================//
//============================================================================//
