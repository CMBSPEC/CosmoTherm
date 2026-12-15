//============================================================================//
//
// class for treating xc, Imu and Jbb treatment
//
//============================================================================//
// Authors       : Sara Evangelista and Jens Chluba
// Implementation: Sept - Dec 2024
//============================================================================//
#include <string>
#include <vector>
#include "xc_Imu_Jbb_treatment.hpp"
#include "freq_hierarchy.hpp"

namespace
{
    constexpr double br_redshift_exponent = -0.672;
    constexpr double br_ion_exponent = 0.5;
}

void xc_Imu_Jbb_treatment::init(Cosmos &cosm, string selection)
{
    string Jbb_filename=string(THERMALIZEPATH)+"frequency_hierarchy_module/Jbb-data/Jbb_heat.dat";

    // save Theta_CMB_0
    Theta_CMB_0=cosm.ThetaCMB(0); //take the initial value from class Cosmos and then evolve analitically
    pre_selection=selection; 
    
    // import data and initialise the Jbb spline
    vector<int> spline_temp;
    load_data_from_file_loglog(Jbb_filename, 2, spline_temp);
    spline_mem_lnJbb=spline_temp[0]; //because the routine requires a vector

    // convert into Imu over given range
    double lzmax=Get_xmax_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::init")*0.999;
    double lzmin=log(4.5e+4);

    int nz=1000;
    vector<double> lzarr;         //create a vector of redshift over which compute Imu
    init_xarr(lzmin, lzmax, lzarr, nz, 0, 0); // evaluate on this log range in linear spacing

    vector<double> dlnJ_dz(nz), Imuz(nz);
    for(int i=0; i<nz; i++) //compute Imu only down to 2e4, below it is set to 0
    {
        double z=exp(lzarr[i]), eps=0.01;
        double dtau_dz = cosm.dtau_C_dz(z);
        double x_dc_0=get_x_dc(z);
        double fac=dtau_dz * FH_constants::gamma_N * x_dc_0 * Theta_CMB(z);
        
        dlnJ_dz[i]=-( get_lnJbb(z*(1.0+eps)) - get_lnJbb(z*(1.0-eps)) )/(2.0*z*eps);
        Imuz[i]   = -dlnJ_dz[i]/fac;
    }

    spline_mem_dlnJbb_dz=calc_spline_coeffies_JC((int)nz, &lzarr[0], &dlnJ_dz[0]," dlnJ_dz-spline "); //imu spline
    spline_mem_Imu=calc_spline_coeffies_JC((int)nz, &lzarr[0], &Imuz[0]," Imu-spline "); //imu spline

    //output_Jbb("./outputs/Jbb.dat");
    //output_dlnJbb_dz("./outputs/dlnJbb_dlnz.dat");
    //output_all_info("./outputs/all_info_xc_Imu_Jbb_treatment.dat");
    //exit(1);
}

//============================================================================//
xc_Imu_Jbb_treatment::xc_Imu_Jbb_treatment()
{
    spline_mem_lnJbb=spline_mem_dlnJbb_dz=spline_mem_Imu=-99;
    Theta_CMB_0=4.55e-10;
}

xc_Imu_Jbb_treatment::xc_Imu_Jbb_treatment(Cosmos &cosm, string selection)
{
    // call default constructor
    xc_Imu_Jbb_treatment();
    
    init(cosm);
}

xc_Imu_Jbb_treatment::~xc_Imu_Jbb_treatment()
{
    if(spline_mem_lnJbb!=-99) free_spline_JC(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::~xc_Imu_Jbb_treatment");
    if(spline_mem_dlnJbb_dz!=-99) free_spline_JC(spline_mem_dlnJbb_dz, "xc_Imu_Jbb_treatment::~xc_Imu_Jbb_treatment");
    if(spline_mem_Imu!=-99) free_spline_JC(spline_mem_Imu, "xc_Imu_Jbb_treatment::~xc_Imu_Jbb_treatment");
}

//============================================================================//
// get Jbb and Imu
//============================================================================//
double xc_Imu_Jbb_treatment::get_lnJbb(double z)
{
    if(spline_mem_lnJbb==-99)
        throw_error("xc_Imu_Jbb_treatment::get_lnJbb", "spline not loaded", 1);

    double lzmax=Get_xmax_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::get_lnJbb");
    double lzmin=Get_xmin_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::get_lnJbb");

    double lnJbbz=0;
    if(log(z)<lzmax && log(z)>lzmin) lnJbbz = calc_spline_JC(log(z), spline_mem_lnJbb);

    return lnJbbz;
}

double xc_Imu_Jbb_treatment::get_Jbb(double z)
{ return exp(get_lnJbb(z)); }

//============================================================================//
double xc_Imu_Jbb_treatment::get_dlnJbb_dz(double z)
{
    if(spline_mem_dlnJbb_dz==-99)
        throw_error("xc_Imu_Jbb_treatment::get_dlnJbb_dz", "spline not loaded", 1);

    double lzmax=Get_xmax_spline(spline_mem_dlnJbb_dz, "xc_Imu_Jbb_treatment::get_Jbb");
    double lzmin=Get_xmin_spline(spline_mem_dlnJbb_dz, "xc_Imu_Jbb_treatment::get_Jbb");

    double dlnJbb_dz=0;
    if(log(z)<lzmax && log(z)>lzmin) dlnJbb_dz = calc_spline_JC(log(z), spline_mem_dlnJbb_dz);

    return dlnJbb_dz;
}

//============================================================================//
double xc_Imu_Jbb_treatment::get_Imu(double z)
{
    if(spline_mem_Imu==-99)
        throw_error("xc_Imu_Jbb_treatment::get_Imu", "spline not loaded", 1);

    double lzmax=Get_xmax_spline(spline_mem_Imu, "xc_Imu_Jbb_treatment::get_Imu");
    double lzmin=Get_xmin_spline(spline_mem_Imu, "xc_Imu_Jbb_treatment::get_Imu");

    double Imuz=0;
    if(log(z)<lzmax && log(z)>lzmin) Imuz = calc_spline_JC(log(z), spline_mem_Imu);
    else if(log(z)<=lzmin) Imuz = 0;
    else if(log(z)>=lzmax) Imuz = calc_spline_JC(lzmax, spline_mem_Imu);

    return Imuz;
}

//============================================================================//
// critical frequencies
//============================================================================//
double xc_Imu_Jbb_treatment::Theta_CMB(double z){ return Theta_CMB_0*(1.0+z); }

double xc_Imu_Jbb_treatment::get_x_dc(double z)
{ return 8.6e-3*pow((1.0+z)/2.0e+6, 0.5); }

//============================================================================//
double xc_Imu_Jbb_treatment::get_x_dc_rel(double z)
{
    double x_dc_0 = get_x_dc(z);

    return x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*Theta_CMB(z)), 0.5);
}

//============================================================================//
double xc_Imu_Jbb_treatment::get_x_br(double z)
{ return 1.23e-3*pow((1.0+z)/2.0e+6, br_redshift_exponent); }

//============================================================================//
double xc_Imu_Jbb_treatment::get_x_dcbr(double z, bool relativistic)
{
    double x_dc=(relativistic ? get_x_dc_rel(z) : get_x_dc(z));
    double x_br=get_x_br(z);

    return pow(pow(x_dc, 2.0)+pow(x_br, 2.0), 0.5);
}

//============================================================================//
bool xc_Imu_Jbb_treatment::is_dc_br_treatment(const string& selection)
{
    //----- Accept the previous spelling in existing run files and API calls. -----
    return selection=="xc_dc_br" || selection=="xc_dc+xc_br";
}

//============================================================================//
double xc_Imu_Jbb_treatment::get_x_crit(double z, string selection)
{
    double xc=1.0e-3;

    // DC only (non-relativistic)
    if(selection=="xc_dc") xc=get_x_dc(z);
    // DC only (relativistic)
    else if(selection=="xc_dc_rel") xc=get_x_dc_rel(z);
    // BR only
    else if(selection=="xc_br") xc=get_x_br(z);
    // DC + BR relativistic
    else if(is_dc_br_treatment(selection)) xc=get_x_dcbr(z, 1);
    // Visibility-calibrated effective turnover (Evangelista et al., arXiv:2501.12822).
    else if(selection=="xc_corr") xc=get_x_dc(z)*get_Imu(z);
    // add case without emission
    else if(selection=="no_emission") xc=0.0;
    // unknown case...
    else throw_error("compute_x_crit", "xc mode unknown", 2);

    return xc;
}

//============================================================================//
double xc_Imu_Jbb_treatment::get_x_crit(double z)
{ return get_x_crit(z, pre_selection); }

xc_Imu_Jbb_treatment::local_response xc_Imu_Jbb_treatment::get_x_crit_response(double z)
{
    // Use the DC-only gauge response for xc_corr until its dedicated setup is available [JC]
    if(pre_selection=="xc_dc" || pre_selection=="xc_corr") return {0.5, 0.0};

    // The BR turnover is proportional to sqrt(n_i) at fixed temperature and
    // composition. The fitted redshift exponent already includes n_i ~ T^3.
    const double br_temperature = br_redshift_exponent - 3.0*br_ion_exponent;
    if(pre_selection=="xc_br") return {br_temperature, br_ion_exponent};

    if(pre_selection=="xc_dc_rel" || is_dc_br_treatment(pre_selection))
    {
        const double dc = 0.5*get_x_dc(z);
        const double temperature = 14.16*Theta_CMB(z);
        const double dc_temperature = 0.5 + 0.25*dc/(1.0+dc)
                                          - 0.5*temperature/(1.0+temperature);
        if(pre_selection=="xc_dc_rel") return {dc_temperature, 0.0};

        // x_c^2 = x_dc,rel^2 + x_br^2.
        const double dc_rel = get_x_dc_rel(z);
        const double br = get_x_br(z);
        const double br_weight = br*br/(dc_rel*dc_rel + br*br);
        return {(1.0-br_weight)*dc_temperature + br_weight*br_temperature,
                br_weight*br_ion_exponent};
    }

    // No emission has no local rate response.
    return {0.0, 0.0};
}

//============================================================================//
// various outputs for checking and enjoying
//============================================================================//
void xc_Imu_Jbb_treatment::output_Jbb(string filename)
{
    double lzmax=Get_xmax_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::output_Jbb")*0.999;
    double lzmin=Get_xmin_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::output_Jbb")*1.001;

    int nz=2000;
    vector<double> zarr;
    init_xarr(exp(lzmin), exp(lzmax), zarr, nz, 1, 0);

    ofstream ofile(filename.c_str());
    if(!ofile) throw_error(filename, "Unable to open output file " + filename, 1);
    ofile.precision(16);

    ofile << "#####################################################################" << endl;
    ofile << "# z | -lnJbb | Jbb" << endl;

    for(int i=0; i<nz; i++) // print in the file z xc Imu
        ofile << zarr[i] << " " << -get_lnJbb(zarr[i]) << " " << get_Jbb(zarr[i]) << endl;

    ofile.close();
    return;
}

//============================================================================//
void xc_Imu_Jbb_treatment::output_dlnJbb_dz(string filename)
{
    double lzmax=Get_xmax_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::output_Jbb")*0.999;
    double lzmin=Get_xmin_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::output_Jbb")*1.001;

    int nz=2000;
    vector<double> zarr;
    init_xarr(exp(lzmin), exp(lzmax), zarr, nz, 1, 0);

    ofstream ofile(filename.c_str());
    if(!ofile) throw_error(filename, "Unable to open output file " + filename, 1);
    ofile.precision(16);

    ofile << "#####################################################################" << endl;
    ofile << "# z | dlnJbb/dz" << endl;

    for(int i=0; i<nz; i++) //print in the file z xc Imu
        ofile << zarr[i] << " " << get_dlnJbb_dz(zarr[i]) << endl;

    ofile.close();
    return;
}

//============================================================================//
void xc_Imu_Jbb_treatment::output_all_info(string filename)
{
    double lzmax=Get_xmax_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::output_Jbb")*0.999;
    double lzmin=Get_xmin_spline(spline_mem_lnJbb, "xc_Imu_Jbb_treatment::output_Jbb")*1.001;

    int nz=2000;
    vector<double> zarr;
    init_xarr(exp(lzmin), exp(lzmax), zarr, nz, 1, 0);

    ofstream ofile(filename.c_str());
    if(!ofile) throw_error(filename, "Unable to open output file " + filename, 1);
    ofile.precision(16);

    ofile << "#####################################################################" << endl;
    ofile << "# z       Imu       x_dc        x_dcbr         X_corr" << endl;

    for(int i=0; i<nz; i++) //print in the file z xc Imu
    {
        double z=zarr[i];
        double Imuz = get_Imu(z);
        double xc_dc= get_x_dc(z);
        double xc_dcbr= get_x_dcbr(z, 1);
        double xc_corr=get_x_crit(z, "xc_corr");

        ofile << z << " " << Imuz << " " << xc_dc << " " << xc_dcbr << " " << xc_corr << endl;
    }

    ofile.close();
    return;
}

