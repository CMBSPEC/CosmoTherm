//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include <iomanip>
#include <algorithm>

#include "freq_hierarchy.hpp"
#include "spectral_shapes.hpp"
#include "routines.h"
#include "Integration_routines.h"


// x_crit function
double get_x_crit(const double& z)
{
    double x_dc_0 = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5);
    double x_dc = x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*4.55e-10*(1.0+z)), 0.5);
    double x_br = 1.23e-3*pow((1.0+z)/2.0e+6, -0.672);

    return pow(pow(x_dc, 2.0)+pow(x_br, 2.0), 0.5);
}

double get_x_crit(const double& z, const double& theta_cmb)
{
    double x_dc_0 = 8.6e-3*pow((1.0+z)/2.0e+6, 0.5);
    double x_dc = x_dc_0*pow((1.0+0.5*x_dc_0)/(1.0+14.16*theta_cmb), 0.5);
    double x_br = 1.23e-3*pow((1.0+z)/2.0e+6, -0.672);

    return pow(pow(x_dc, 2.0)+pow(x_br, 2.0), 0.5);
}

//============================================================================//
// Freq_solver class
//============================================================================//
Freq_solver::Freq_solver(FH_ODE_def* ode_ptr): ode_def{ode_ptr}
{}

// ODE definition //
void Freq_solver::set_ode_def(FH_ODE_def* new_ode_def)
{
    delete ode_def;
    ode_def = new_ode_def;
}

// Run solver //
void Freq_solver::solve_system(const double& z_start, const double& z_end, const int& zpts)
{
    //========================================================================//
    // Solver memory
    //========================================================================//
    ODE_solver::ODE_Solver_data ODE_Solver_info;
    ODE_Solver_info.p = ode_def;

    //========================================================================//
    // Loop variables
    //========================================================================//
    double dz_min_fac{ 1.0e-6 };
    double dz_max_fac{ 0.1 };
    int maxorder{ 6 };

    ode_def->state.z = z_start;

    double* z_vals = new double[zpts];
    init_xarr(z_start, z_end, z_vals, zpts, 1, 0);

    //========================================================================//
    // Initialise perturbation
    //========================================================================//
    ODE_Solver_info.reset_Solver_Info();
    ODE_Solver_set_up_solution_and_memory(ode_def->state, ode_def->tolerance,
                                          ODE_Solver_info,
                                          [](int* neq, double* z, double* y, double* f, int col, void* p)
                                            { ((FH_ODE_def*) p)->def_ODE(*neq, *z, y, f, col); },
                                          ode_def->num_jac);  // 1 == numerical jacobian


    //========================================================================//
    // Main loop
    //========================================================================//
    notify(solver_start);
    for (int i{1}; i<zpts; ++i){
        ODE_Solver_Solve_history_PDE_ODE_OAE(z_vals[i-1], z_vals[i],
                                             dz_min_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             dz_max_fac*fabs(z_vals[i-1] - z_vals[i]),
                                             ode_def->state, ODE_Solver_info,
                                             ode_def->number_eqs, 0, maxorder);
        notify(solver_step);
    }
    notify(solver_finished);

    // Clear memory and free structures
    ODE_Solver_info.clear();
    delete[] z_vals;

    return;
}

//============================================================================//
// ODE setups
//============================================================================//

void y0_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double mu{ state[1] };
    double theta{ state[2] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    if (col < 0)
    {
        f[0] = heating->eval(z)/4.0/(-jacobian) - 4.0*y;
        f[1] = FH_constants::gamma_rho*16.0*y - FH_constants::gamma_N*xc*mu;
        f[2] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    }
    else if (col == 0)
    {
        f[0] = -4.0;
        f[1] = FH_constants::gamma_rho*16.0;
    }
    else if (col == 1)
    {
        f[1] = -FH_constants::gamma_N*xc;
        f[2] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc;
    }

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y1_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double mu{ state[2] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    if (col<0) f[0] += heating->eval(z)/(-jacobian)/4.0;
    else if (col == 0) y1 = mu = 0;
    else if (col == 1) y = mu = 0;
    else if (col == 2) y = y1 = 0;
    else if (col == 4) y = y1 = mu = 0;

    f[0] += 7.8713731936994015*y + 35.958152552403330033*y1;
    f[1] += -8.490692110779487587*y - 26.125434863074988453*y1;
    f[2] += 3.4698143122146871631*y - 55.08907224609559488*y1;
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_T*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y3_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double y2{ state[2] };
    double y3{ state[3] };
    double mu{ state[4] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 9.81459003001973826*y + 10.03171979191351541*y1 + 7.82773582187999794*y2 + 109.392650931622098*y3;
    f[1] = -11.18524344238977199*y + 3.04625373337736423*y1 + 8.92070137116385257*y2 - 177.225131909663864*y3;
    f[2] = 1.6009429962226173*y - 13.0294826116446865*y1 - 2.06123935881364866*y2 + 168.4476718430167126*y3;
    f[3] = -0.328396359250606894*y + 0.424437294632993339*y1 - 14.82660655505772119*y2 - 80.39968464917849*y3;
    f[4] = 0.549655894585322528*y - 2.64964143752293149*y1 + 0.781055384284768098*y2 - 113.2599874826140538*y3;

    // Heating
    f[0] += heating->eval(z)/(-jacobian)/4.0;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y5_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double y2{ state[2] };
    double y3{ state[3] };
    double y4{ state[4] };
    double y5{ state[5] };
    double mu{ state[6] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.3629126192929358*y + 7.37081725553498604*y1 + 7.7205553978995895*y2 + 18.6272188286601094*y3 + 31.9563865192449516*y4 + 454.34731053760927*y5;
    f[1] = -12.2297923108402135*y + 8.6611996172664898*y1 + 7.9943238074002682*y2 - 13.4349673291950241*y3 - 27.423596351096774*y4 - 1040.04008130610043*y5;
    f[2] = 2.5834492578068083*y - 18.8714175723202266*y1 - 0.029213774510651821*y2 + 23.745991207506219*y3 + 27.325893557335958*y4 + 1306.94690035554337*y5;
    f[3] = -0.83359897060586887*y + 3.8521132546831435*y1 - 16.7489984151983068*y2 - 13.0709755121626351*y3 - 6.388584804668676*y4 - 1007.6378725112368*y5;
    f[4] = 0.136988344918700903*y - 1.13018474587277881*y1 + 0.93698232265632971*y2 - 14.9041108721161198*y3 - 0.22261323432836523*y4 + 512.47101926722584*y5;
    f[5] = -0.0073235946395099088*y + 0.15284903142126393*y1 - 0.24149066395436696*y2 - 0.74668227837617208*y3 - 23.348573642680831*y4 - 163.297012148131672*y5;
    f[6] = -0.070791159366374643*y - 0.198203324395852992*y1 + 2.0608785899519918*y2 - 1.21282382384422136*y3 - 10.6389002588273229*y4 - 351.79057406875252*y5;

    // Heating
    f[0] += heating->eval(z)/(-jacobian)/4.0;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y7_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double y2{ state[2] };
    double y3{ state[3] };
    double y4{ state[4] };
    double y5{ state[5] };
    double y6{ state[6] };
    double y7{ state[7] };
    double mu{ state[8] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.239896397054703*y + 7.0611917196798501*y1 + 11.0845931999025011*y2 + 17.695700936880063*y3 + 10.693198759950508*y4 + 3.15545574002036*y5 + 78.60960303715046*y6 + 2454.508414157811*y7;
    f[1] = -11.891396233466161*y + 9.310668964133013*y1 - 1.0472337543588642*y2 - 8.841328563654354*y3 + 30.40845413735606*y4 + 56.87221226716226*y5 - 172.9190109124546*y6 - 7198.917367177554*y7;
    f[2] = 2.10714578023678*y - 19.55342092670439*y1 + 12.453374255167958*y2 + 14.948927244483311*y3 - 53.31791790773031*y4 - 71.43981431272579*y5 + 312.6139184491309*y6 + 11254.990685073885*y7;
    f[3] = -0.4198498363989989*y + 4.248328926405859*y1 - 27.38622871798903*y2 - 3.458698428926817*y3 + 63.02446358786419*y4 + 49.78980235267001*y5 - 341.9288292516448*y6 - 11211.407438897193*y7;
    f[4] = -0.0993690350012076*y - 1.238121796810065*y1 + 6.889285729764088*y2 - 21.5842944907289*y3 - 39.48941337891604*y4 - 7.153660622979777*y5 + 245.9492352545765*y6 + 7671.534932955723*y7;
    f[5] = 0.08104065844071824*y + 0.13726811323596923*y1 - 2.408093270247381*y2 + 2.31249103435499*y3 - 8.850657624739914*y4 - 8.919802500359639*y5 - 105.74014089530181*y6 - 3681.693821945026*y7;
    f[6] = -0.02043591717229318*y + 0.01978205500115984*y1 + 0.4840843657780638*y2 - 0.8699694350613628*y3 - 3.300184948595779*y4 - 24.16497959236506*y5 + 20.31969321203818*y6 + 1244.2674698945502*y7;
    f[7] = 0.002168465456422468*y - 0.006810000095781551*y1 - 0.04642109058114817*y2 + 0.13962314988844123*y3 + 0.3348290574378131*y4 - 0.7953946702522861*y5 - 35.32667570466078*y6 - 287.4037519266106*y7;
    f[8] = 0.004480539467936617*y + 0.11828800517680926*y1 - 0.13088144002795545*y2 - 1.918628512847612*y3 + 2.785785940808542*y4 + 14.881599400805404*y5 - 8.839790352460392*y6 - 1377.5695744664379*y7;

    // Heating
    f[0] += heating->eval(z)/(-jacobian)/4.0;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y9_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double y2{ state[2] };
    double y3{ state[3] };
    double y4{ state[4] };
    double y5{ state[5] };
    double y6{ state[6] };
    double y7{ state[7] };
    double y8{ state[8] };
    double y9{ state[9] };
    double mu{ state[10] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.24978374759731*y + 7.364415654769701*y1 + 10.8066460449612136*y2 + 12.82280555117012*y3 + 15.77594572863953*y4 + 46.5054956142829*y5 + 71.5629209966255*y6 - 123.792970129084*y7 - 485.188170167621*y8 + 13957.5232459023*y9;
    f[1] = -11.9388973010331*y + 8.35928757986426*y1 + 0.18282629990091*y2 + 6.5352987126049*y3 + 9.89701942693043*y4 - 81.5870949716249*y5 - 108.9271742184022*y6 + 659.131009481017*y7 + 1692.50421719857*y8 - 49336.7551772027*y9;
    f[2] = 2.20853808231667*y - 17.991522378479*y1 + 9.92543160462584*y2 - 10.41965504876753*y3 - 13.1605583763638*y4 + 159.346080974267*y5 + 148.061775845421*y6 - 1316.8274197878*y7 - 2723.71693027603*y8 + 92133.4782710411*y9;
    f[3] = -0.55079230920775*y + 2.60675920207401*y1 - 24.1997499541031*y2 + 23.3335892413501*y3 + 14.0668756492139*y4 - 196.387131287394*y5 - 107.0239930918842*y6 + 1659.20266015041*y7 + 2712.1660259447*y8 - 111872.503878435*y9;
    f[4] = 0.0148402574925847*y - 0.0428032819667217*y1 + 4.15926167664976*y2 - 41.1935904703858*y3 + 1.38360162087722*y4 + 174.901593680264*y5 + 26.960831364405*y6 - 1435.27411679093*y7 - 1756.48000732084*y8 + 96226.7649433896*y9;
    f[5] = 0.01038350296541876*y - 0.483196133624119*y1 - 0.7439193666732*y2 + 12.551755820266*y3 - 33.2170031560355*y4 - 105.1091395279549*y5 + 36.8387609635819*y6 + 885.670308798688*y7 + 708.178091752326*y8 - 60961.5345535793*y9;
    f[6] = 0.01091344350624251*y + 0.249931618113663*y1 - 0.244879051892528*y2 - 4.69537576559259*y3 + 7.16175114294753*y4 + 12.2777202444529*y5 - 45.6320076125068*y6 - 377.693552421612*y7 - 123.211707129171*y8 + 28886.9533436257*y9;
    f[7] = -0.0077112708140746*y - 0.0650868093116263*y1 + 0.180342374826692*y2 + 1.118593221307283*y3 - 2.85203696422966*y4 - 10.31138497206101*y5 - 13.6919496367968*y6 + 96.0191493889898*y7 - 26.7825265544534*y8 - 10144.28191293349*y9;
    f[8] = 0.00204008728084046*y + 0.0093443047636143*y1 - 0.0462647046544177*y2 - 0.159396692629474*y3 + 0.637269936555482*y4 + 1.59350839316693*y5 - 4.62778133372859*y6 - 55.0739693209514*y7 - 1.122090621529485*y8 + 2576.47461551342*y9;
    f[9] = -0.00024580460936195*y - 0.000573713627508568*y1 + 0.00545930467550199*y2 + 0.01042773583447075*y3 - 0.0725140194916322*y4 - 0.1157318252390657*y5 + 0.590516671375674*y6 + 1.6878079896218*y7 - 43.2783825610003*y8 - 463.394102165235*y9;
    f[10] = 0.00642937852303192*y - 0.036731076244326*y1 - 0.140929816640662*y2 + 0.535318314880792*y3 + 2.12703267334689*y4 - 6.2408602266696*y5 - 23.0374511366589*y6 + 38.9443953166476*y7 + 262.939683558964*y8 - 5617.89531934503*y9;

    // Heating
    f[0] += heating->eval(z)/(-jacobian)/4.0;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y11_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double y2{ state[2] };
    double y3{ state[3] };
    double y4{ state[4] };
    double y5{ state[5] };
    double y6{ state[6] };
    double y7{ state[7] };
    double y8{ state[8] };
    double y9{ state[9] };
    double y10{ state[10] };
    double y11{ state[11] };
    double mu{ state[12] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.2759023314391*y + 7.2535370574838*y1 - 3808.4614397114*y10 + 71151.64757022*y11 + 10.2319507849122*y2 + 14.357209431445*y3 + 24.3009451731574*y4 + 30.3347854506639*y5 - 26.07159588139*y6 - 49.14641525955*y7 + 602.2057065848*y8 + 1671.0770366444*y9;
    f[1] = -12.030477430469*y + 8.81220566471*y1 + 18940.567497685*y10 - 278947.11634892*y11 + 2.2008257755479*y2 + 0.14033612441702*y3 - 20.54735593206*y4 - 12.231664590522*y5 + 246.7140721334*y6 + 271.21558876289*y7 - 2404.3305511143*y8 - 5600.547092445*y9;
    f[2] = 2.3780941906393*y - 18.936172890594*y1 - 44982.44665412*y10 + 583529.1610006*y11 + 6.184352370655*y2 + 3.0989266944239*y3 + 44.12039078877*y4 + 10.004576297858*y5 - 532.39499711854*y6 - 389.91081255486*y7 + 5331.2616371945*y8 + 10072.995437626*y9;
    f[3] = -0.7556296209122*y + 3.8764094305648*y1 + 67587.52819942*y10 - 810225.7016582*y11 - 19.674353413584*y2 + 4.9699467765654*y3 - 56.24038678287*y4 + 9.37092037659*y5 + 741.6604134213*y6 + 286.75175247734*y7 - 7587.733517572*y8 - 11423.353241662*y9;
    f[4] = 0.19087042755848*y - 1.2510977109674*y1 - 71107.99935539*y10 + 817965.8969699*y11 + 0.26493056207692*y2 - 23.558171136269*y3 + 62.81368483758*y4 - 25.044375624876*y5 - 726.6773023481*y6 - 25.279634744337*y7 + 7613.977381431*y8 + 8705.584234546*y9;
    f[5] = -0.10165845665855*y + 0.369808898166*y1 + 55009.88569547*y10 - 628855.3581918*y11 + 1.7386337155617*y2 - 0.0010613983156053*y3 - 73.04044528996*y4 + 38.715902931353*y5 + 533.93236707494*y6 - 176.89674820403*y7 - 5627.792983097*y8 - 4396.5184864306*y9;
    f[6] = 0.06468842048397*y - 0.20693709388413*y1 - 31977.749169633*y10 + 377394.95668391*y11 - 1.4385610214707*y2 + 2.0803937894993*y3 + 26.684386995411*y4 - 66.11699545313*y5 - 294.0585732684*y6 + 225.66414794906*y7 + 3127.9857402144*y8 + 1252.9171216854*y9;
    f[7] = -0.027086138610538*y + 0.12165226278403*y1 + 14017.376326558*y10 - 178418.13064403*y11 + 0.6114325082337*y2 - 1.6728457425161*y3 - 10.076753202525*y4 + 22.300560522124*y5 + 80.405103351*y6 - 164.90481269069*y7 - 1296.1928115259*y8 + 38.47010441757*y9;
    f[8] = 0.007191483780127*y - 0.048290266965935*y1 - 4541.2653042532*y10 + 66377.31068023*y11 - 0.16124827091208*y2 + 0.709119167467*y3 + 2.6270158378447*y4 - 8.652734230011*y5 - 31.302316443033*y6 + 30.007366874344*y7 + 371.75140823345*y8 - 212.57543583372*y9;
    f[9] = -0.0011805267247092*y + 0.012441175044017*y1 + 1033.5152397728*y10 - 19035.038473156*y11 + 0.026440051560632*y2 - 0.18762255138411*y3 - 0.45559945511673*y4 + 2.2479829456554*y5 + 5.960965714985*y6 - 18.780519683584*y7 - 122.26158386576*y8 + 68.83121679243*y9;
    f[10] = 0.00010523722455107*y - 0.0019818599379054*y1 - 190.38081668154*y10 + 4058.237246426*y11 - 0.0023857772828689*y2 + 0.030470731773152*y3 + 0.047583738897279*y4 - 0.36804337709466*y5 - 0.7117767388128*y6 + 3.3206333452189*y7 + 11.180265720702*y8 - 65.204343679*y9;
    f[11] = -1.8271683100157e-6*y + 0.00016962052497719*y1 - 35.125255059496*y10 - 634.9168877636*y11 + 0.000047606805682165*y2 - 0.0026683340296126*y3 - 0.0019918695776913*y4 + 0.033068206962329*y5 + 0.040401344113912*y6 - 0.32364101894691*y7 - 0.7929590305146*y8 + 2.5149156268298*y9;
    f[12] = -0.0045834582651706*y - 0.009772593058002*y1 + 305.65164294284*y10 - 24432.774755377*y11 + 0.10048376103626*y2 + 0.20150666943308*y3 - 1.296867718697*y4 - 3.3278691132181*y5 + 14.024718818799*y6 + 46.407109343623*y7 - 107.89394016557*y8 - 639.7724606854*y9;

    // Heating
    f[0] += heating->eval(z)/(-jacobian)/4.0;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y13_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double y2{ state[2] };
    double y3{ state[3] };
    double y4{ state[4] };
    double y5{ state[5] };
    double y6{ state[6] };
    double y7{ state[7] };
    double y8{ state[8] };
    double y9{ state[9] };
    double y10{ state[10] };
    double y11{ state[11] };
    double y12{ state[12] };
    double y13{ state[13] };
    double mu{ state[14] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.2583177*y + 7.17888883*y1 - 5953.7292*y10 + 15285.8225*y11 + 99364.278*y12 + 795172.34*y13 + 10.614245098*y2 + 15.72988183*y3 + 19.720864096*y4 + 9.7182377*y5 + 17.4101523*y6 + 223.756893*y7 + 378.610052*y8 - 1784.99466*y9;
    f[1] = -11.9520504*y + 9.0956934*y1 + 23632.634*y10 - 80072.797*y11 - 415937.217*y12 - 3.18015431e6*y13 + 0.49168837*y2 - 5.1990997*y3 + 0.397727907*y4 + 69.92614*y5 + 39.2949755*y6 - 843.07281*y7 - 1127.08544*y8 + 8931.4052*y9;
    f[2] = 2.19824469*y - 19.5072328*y1 - 47947.962*y10 + 207876.444*y11 + 905849.39*y12 + 6.7776376e6*y13 + 10.1103368*y2 + 14.0921528*y3 - 4.7390609*y4 - 162.747869*y5 - 35.1753412*y6 + 2000.96593*y7 + 1954.6602*y8 - 21841.7922*y9;
    f[3] = -0.48669773*y + 4.63519442*y1 + 62640.36*y10 - 345308.288*y11 - 1.28601282e6*y12 - 9.622391e6*y13 - 25.5528609*y2 - 9.9623354*y3 + 17.8165014*y4 + 248.850839*y5 - 27.7932698*y6 - 3090.47023*y7 - 1999.8985*y8 + 34602.2709*y9;
    f[4] = -0.098225908*y - 1.97890815*y1 - 57124.442*y10 + 407618.885*y11 + 1.30418498e6*y12 + 1.00047365e7*y13 + 6.5915258*y2 - 8.8974304*y3 - 17.7164265*y4 - 265.079097*y5 + 124.439957*y6 + 3422.38058*y7 + 1109.55147*y8 - 39203.5428*y9;
    f[5] = 0.133378642*y + 0.89714944*y1 + 37292.6505*y10 - 360768.539*y11 - 987815.9*y12 - 8.0196309e6*y13 - 3.41029156*y2 - 10.9011062*y3 - 6.8946368*y4 + 221.117103*y5 - 175.591199*y6 - 2845.95551*y7 + 24.9060323*y8 + 33405.5471*y9;
    f[6] = -0.083998427*y - 0.50256046*y1 - 17024.2957*y10 + 246463.175*y11 + 570403.54*y12 + 5.1166903e6*y13 + 1.82186721*y2 + 8.3745586*y3 - 15.5579442*y4 - 173.984831*y5 + 165.152392*y6 + 1835.1376*y7 - 663.0419*y8 - 21983.5886*y9;
    f[7] = 0.0471987905*y + 0.25085756*y1 + 4723.03624*y10 - 131828.16*y11 - 251735.558*y12 - 2.65095883e6*y13 - 1.01904067*y2 - 4.52468785*y3 + 11.2214832*y4 + 72.530305*y5 - 154.063199*y6 - 930.54584*y7 + 702.54165*y8 + 11317.7482*y9;
    f[8] = -0.0222569783*y - 0.092207981*y1 - 136.565246*y10 + 55342.558*y11 + 83635.604*y12 + 1.13099625e6*y13 + 0.48572233*y2 + 1.7240362*y3 - 5.8926525*y4 - 27.1189098*y5 + 63.638863*y6 + 318.336603*y7 - 461.954154*y8 - 4553.70602*y9;
    f[9] = 0.0080346732*y + 0.0237372004*y1 - 586.15255*y10 - 18072.9675*y11 - 19941.0976*y12 - 398985.135*y13 - 0.17621812*y2 - 0.466473021*y3 + 2.23606351*y4 + 7.5419391*y5 - 24.4161106*y6 - 103.916165*y7 + 152.484557*y8 + 1383.63481*y9;
    f[10] = -0.00213098343*y - 0.00409613135*y1 + 264.482466*y10 + 4462.9036*y11 + 3047.06048*y12 + 116600.733*y13 + 0.0468448408*y2 + 0.088212717*y3 - 0.61216021*y4 - 1.52855974*y5 + 6.8307293*y6 + 22.6761427*y7 - 59.041657*y8 - 373.08021*y9;
    f[11] = 0.000403963657*y + 0.000406901099*y1 - 132.101832*y10 - 857.30666*y11 - 206.776895*y12 - 27550.5988*y13 - 0.0088981117*y2 - 0.010828858*y3 + 0.119260704*y4 + 0.214669402*y5 - 1.36821758*y6 - 3.53143815*y7 + 12.7787024*y8 + 55.771599*y9;
    f[12] = -0.000050586769*y - 0.0000103032512*y1 + 13.9903355*y10 + 47.339085*y11 - 80.200183*y12 + 5116.3269*y13 + 0.00111679842*y2 + 0.00071212285*y3 - 0.0153175703*y4 - 0.0188212428*y5 + 0.180860484*y6 + 0.35979086*y7 - 1.8010419*y8 - 6.2952122*y9;
    f[13] = 3.61670602e-6*y - 2.68117242e-6*y1 - 1.33728882*y10 - 6.8602466*y11 - 48.922632*y12 - 738.84822*y13 - 0.00008012982*y2 + 3.18908315e-6*y3 + 0.00113094287*y4 + 0.00066875225*y5 - 0.0138632894*y6 - 0.0186130811*y7 + 0.148122267*y8 + 0.389101187*y9;
    f[14] = -0.00095844234*y + 0.0173162535*y1 + 1901.71286*y10 - 1020.84372*y11 - 26368.0568*y12 - 260749.442*y13 + 0.022646648*y2 - 0.266663299*y3 - 0.47528798*y4 + 3.23936729*y5 + 8.2541914*y6 - 34.1924475*y7 - 128.065474*y8 + 281.436457*y9;

    // Heating
    f[0] += heating->eval(z)/(-jacobian)/4.0;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y15_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double y1{ state[1] };
    double y2{ state[2] };
    double y3{ state[3] };
    double y4{ state[4] };
    double y5{ state[5] };
    double y6{ state[6] };
    double y7{ state[7] };
    double y8{ state[8] };
    double y9{ state[9] };
    double y10{ state[10] };
    double y11{ state[11] };
    double y12{ state[12] };
    double y13{ state[13] };
    double y14{ state[14] };
    double y15{ state[15] };
    double mu{ state[16] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.247096*y + 7.2598842*y1 + 6060.236*y10 + 24002.114*y11 - 52015.92*y12 - 393393.*y13 + 10.869824334*y2 + 14.55830219*y3 + 15.397257*y4 + 22.5743884*y5 + 82.12231*y6 + 111.19486*y7 - 520.3658*y8 - 1292.2474*y9 + 230698.33*y14 + 1.4568739e7*y15;
    f[1] = -11.905186*y + 8.704679*y1 - 31738.07*y10 - 104559.91*y11 + 301812.5*y12 + 1.806784e6*y13 - 0.5799576*y2 + 0.5400486*y3 + 19.022031*y4 + 5.230679*y5 - 245.98737*y6 - 243.934*y7 + 2922.031*y8 + 5520.091*y9 - 1.9419324e6*y14 - 6.823226e7*y15;
    f[2] = 2.0944789*y - 18.534232*y1 + 85215.88*y10 + 237881.92*y11 - 857243.9*y12 - 4.311512e6*y13 + 12.491867*y2 - 0.3354228*y3 - 47.13078*y4 + 2.86554*y5 + 627.0352*y6 + 412.0869*y7 - 7609.903*y8 - 11537.809*y9 + 6.562032e6*y14 + 1.674249e8*y15;
    f[3] = -0.3340751*y + 3.045117*y1 - 148881.95*y10 - 353552.2*y11 + 1.5649598e6*y12 + 6.758106e6*y13 - 29.06867*y2 + 13.808143*y3 + 81.8795*y4 - 27.894858*y5 - 1047.0854*y6 - 364.6956*y7 + 12956.223*y8 + 15369.353*y9 - 1.338502e7*y14 - 2.7229304e8*y15;
    f[4] = -0.26204205*y - 0.09292644*y1 + 187574.42*y10 + 375986.6*y11 - 2.0466035e6*y12 - 7.656251e6*y13 + 10.379812*y2 - 37.28732*y3 - 88.40848*y4 + 69.3603*y5 + 1269.5694*y6 + 58.16403*y7 - 15945.296*y8 - 13960.989*y9 + 1.8987592e7*y14 + 3.23582e8*y15;
    f[5] = 0.26818436*y - 0.8150749*y1 - 179858.4*y10 - 298559.1*y11 + 2.0294047e6*y12 + 6.584468e6*y13 - 6.540775*y2 + 15.031611*y3 + 53.00392*y4 - 87.51871*y5 - 1163.5812*y6 + 314.4158*y7 + 14954.852*y8 + 8522.898*y9 - 2.0090725e7*y14 - 2.959486e8*y15;
    f[6] = -0.17150848*y + 0.7252945*y1 + 135403.89*y10 + 179808.37*y11 - 1.5769185e6*y12 - 4.415014e6*y13 + 3.863532*y2 - 10.326346*y3 - 55.69443*y4 + 50.63798*y5 + 839.6636*y6 - 501.0359*y7 - 11005.084*y8 - 2846.15*y9 + 1.6495351e7*y14 + 2.1486086e8*y15;
    f[7] = 0.09270862*y - 0.4579761*y1 - 81472.07*y10 - 81294.74*y11 + 978955.1*y12 + 2.3370495e6*y13 - 2.0865468*y2 + 6.328252*y3 + 32.85142*y4 - 58.94584*y5 - 524.8697*y6 + 456.3017*y7 + 6473.688*y8 - 437.6717*y9 - 1.0757225e7*y14 - 1.2618671e8*y15;
    f[8] = -0.04135551*y + 0.24074137*y1 + 39531.54*y10 + 26124.363*y11 - 490369.*y12 - 977917.5*y13 + 0.9366031*y2 - 3.399675*y3 - 15.351894*y4 + 35.45715*y5 + 229.35991*y6 - 350.4528*y7 - 3082.127*y8 + 1289.7346*y9 + 5.641941e6*y14 + 6.063542e7*y15;
    f[9] = 0.01448175*y - 0.10400598*y1 - 15489.142*y10 - 4744.017*y11 + 198715.62*y12 + 319694.2*y13 - 0.3296736*y2 + 1.5093705*y3 + 5.594504*y4 - 16.783574*y5 - 84.73182*y6 + 159.39166*y7 + 1122.7468*y8 - 982.6836*y9 - 2.3912025e6*y14 - 2.3964545e7*y15;
    f[10] = -0.003866406*y + 0.0358373*y1 + 4822.611*y10 - 377.5533*y11 - 64806.56*y12 - 79301.62*y13 + 0.08860445*y2 - 0.5326368*y3 - 1.5759225*y4 + 6.176526*y5 + 24.647081*y6 - 61.77019*y7 - 351.2156*y8 + 406.1912*y9 + 816000.1*y14 + 7.800138e6*y15;
    f[11] = 0.0007639437*y - 0.009663069*y1 - 1253.6089*y10 + 550.1352*y11 + 16765.141*y12 + 13874.086*y13 - 0.017706063*y2 + 0.14661379*y3 + 0.3384129*y4 - 1.7562543*y5 - 5.572893*y6 + 18.355194*y7 + 83.36758*y8 - 151.70202*y9 - 221869.7*y14 - 2.0806496e6*y15;
    f[12] = -0.00010594227*y + 0.0019951464*y1 + 231.4677*y10 - 272.26308*y11 - 3431.01*y12 - 1455.3844*y13 + 0.0025085027*y2 - 0.03082874*y3 - 0.05393806*y4 + 0.3795697*y5 + 0.9576223*y6 - 4.123495*y7 - 15.209152*y8 + 37.33058*y9 + 46859.69*y14 + 452013.2*y15;
    f[13] = 8.709136e-6*y - 0.0003064145*y1 - 33.09186*y10 + 49.46503*y11 + 452.6927*y12 - 81.65516*y13 - 0.00021788582*y2 + 0.004817641*y3 + 0.005967876*y4 - 0.06085362*y5 - 0.11929543*y6 + 0.6854905*y7 + 2.0479108*y8 - 6.683064*y9 - 7502.512*y14 - 78304.45*y15;
    f[14] = -1.8604314e-7*y + 0.00003206978*y1 + 3.2264*y10 - 6.793299*y11 - 52.33519*y12 - 33.26619*y13 + 6.743405e-6*y2 - 0.0005123377*y3 - 0.0004025581*y4 + 0.006622404*y5 + 0.009827434*y6 - 0.07702374*y7 - 0.18660222*y8 + 0.7963814*y9 + 731.6347*y14 + 10557.13*y15;
    f[15] = -4.652504e-8*y - 1.9938095e-6*y1 - 0.17970463*y10 + 0.5621352*y11 + 3.149983*y12 - 3.899466*y13 + 8.695845e-7*y2 + 0.00003251373*y3 + 7.160866e-6*y4 - 0.0004326269*y5 - 0.0003954526*y6 + 0.005231505*y7 + 0.0092905*y8 - 0.05771648*y9 - 116.05962*y14 - 1110.8274*y15;
    f[16] = 0.0023373443*y + 0.00339986*y1 - 654.1638*y10 - 5809.532*y11 + 2084.1885*y12 + 83964.04*y13 - 0.05160936*y2 - 0.08093252*y3 + 0.6882175*y4 + 1.5226437*y5 - 7.938694*y6 - 25.278763*y7 + 80.79619*y8 + 389.9378*y9 + 80613.7*y14 - 3.078123e6*y15;

    // Heating
    f[0] += heating->eval(z)/(-jacobian)/4.0;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

//============================================================================//
// FH_screen_update class
//============================================================================//
FH_screen_update::FH_screen_update(Freq_solver* fs):
subject{fs}, connected{true}
{
    subject->add_observer(this);
}

FH_screen_update::~FH_screen_update()
{
    if (connected)
        subject->remove_observer(this);
}

void FH_screen_update::update(size_t, const FH_events& event)
{
    if (event == solver_finished)
        cout << "Solver finished!" << endl;

    else if (event == solver_start)
        cout << "Solver Started!" << endl;

    else if (event == solver_step)
    {
        for (auto& val : subject->get_state())
            cout << left << setw(12) << setprecision(6) << val << "\t";
        cout << endl;
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

//============================================================================//
// FH_sing_amplitudes class
//============================================================================//
FH_sing_amplitudes::FH_sing_amplitudes(Freq_solver* fs, const string& fname):
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_sing_amplitudes::FH_sing_amplitudes", "Unable to open output file " + fname, 1);
    ofile.precision(16);

    ofile << "#z\t" << "y\t" << "mu\t" << "theta" << endl;
}

FH_sing_amplitudes::~FH_sing_amplitudes()
{
    if (connected)
        subject->remove_observer(this);

    ofile.close();
}

void FH_sing_amplitudes::update(size_t, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        for (auto& val : subject->get_state())
            ofile << left << setw(12) << setprecision(6) << val << "\t";
        ofile << endl;
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

//============================================================================//
// FH_sing_spectrum class
//============================================================================//
FH_sing_spectrum::FH_sing_spectrum(Freq_solver* fs, const string& fname):
subject{fs}, connected{true}
{
    subject->add_observer(this);

    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_sing_spectrum::FH_sing_spectrum", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_sing_spectrum::~FH_sing_spectrum()
{
    if (connected)
        subject->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_sing_spectrum::update(size_t subject_id, const FH_events& event)
{
    if (event == solver_step || event == solver_start)
    {
        data.push_back(subject->get_state());
    }

    else if (event == solver_destroyed)
    {
        subject = nullptr;
        connected = false;
    }
}

void FH_sing_spectrum::write_file()
{
    frequency_builder builder{1.0e-2, 5.0e1, 500};

    ofile << "#";
    for (auto& val : builder.get_xvals())
        ofile << left << setw(12) << setprecision(6) << val << "\t";
    ofile << endl;

    ofile << "#";
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
        ofile << left << setw(12) << setprecision(6) << (*data_it)[0] << "\t";
    ofile << endl;

    // Write out data
    data_it = data.begin();
    for (; data_it<data.end(); ++data_it)
    {
        // z, y0, y1, ...
        vector<double> yvec{};
        for (size_t i{1}; i<data_it->size(); ++i)
            yvec.push_back( (*data_it)[i] );
        builder.add_yvec(yvec);

        for (auto& val : builder.get_spectrum())
            ofile << left << setw(12) << setprecision(6) << val << "\t";
        ofile << endl;

        builder.reset_output();
    }
}

//============================================================================//
// FH_finalstate_amplitudes class
//============================================================================//
FH_finalstate_amplitudes::FH_finalstate_amplitudes(const string& fname):
fname{fname}
{
    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_finalstate_amplitudes::FH_finalstate_amplitudes", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_finalstate_amplitudes::~FH_finalstate_amplitudes()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_finalstate_amplitudes::add_subject(Freq_solver* fs, const double& val)
{
    subjects[fs->get_ID()] = fs;
    final_states[fs->get_ID()] = vector<double>{val,};

    fs->add_observer(this);
}

void FH_finalstate_amplitudes::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        for (auto val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
        subjects.erase(subject_id);
    }
}

void FH_finalstate_amplitudes::write_file()
{
    vector<vector<double>> data{};

    // Extract data
    unordered_map<size_t, vector<double>>::iterator it { final_states.begin() };
    for (; it != final_states.end(); ++it)
        data.push_back(it->second);

    // Sort data
    sort(data.begin(), data.end(), [](vector<double> v1, vector<double> v2){ return v1[0] < v2[0]; });

    for (auto& val : {"#z_h", "z_f", "y", "mu", "theta"})
        ofile << left << setw(12) << setprecision(6) << val << "\t";
    ofile << endl;

    // Write out data
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
    {
        for (auto& val : (*data_it))
            ofile << left << setw(12) << setprecision(6) << val << "\t";
        ofile << endl;
    }
}

//============================================================================//
// FH_finalstate_spectrum class
//============================================================================//
FH_finalstate_spectrum::FH_finalstate_spectrum(const string& fname):
fname{fname}
{
    ofile.open(fname.c_str());
    if(!ofile) throw_error("FH_finalstate_spectrum::FH_finalstate_spectrum", "Unable to open output file " + fname, 1);
    ofile.precision(16);
}

FH_finalstate_spectrum::~FH_finalstate_spectrum()
{
    for (const auto& ID_subject : subjects)
        (ID_subject.second)->remove_observer(this);

    write_file();

    ofile.close();
}

void FH_finalstate_spectrum::add_subject(Freq_solver* fs, const double& val)
{
    subjects[fs->get_ID()] = fs;
    final_states[fs->get_ID()] = vector<double>{val,};

    fs->add_observer(this);
}

void FH_finalstate_spectrum::update(size_t subject_id, const FH_events& event)
{
    // Check if solver is in map
    if (subjects.find(subject_id) == subjects.end())
        return;

    else if (event == solver_destroyed)
    {
        for (auto val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
        subjects.erase(subject_id);
    }
}

void FH_finalstate_spectrum::write_file()
{
    vector<vector<double>> data{};

    // Extract data
    unordered_map<size_t, vector<double>>::iterator it { final_states.begin() };
    for (; it != final_states.end(); ++it)
        data.push_back(it->second);

    // Sort data
    sort(data.begin(), data.end(), [](vector<double> v1, vector<double> v2){ return v1[0] > v2[0]; });

    frequency_builder builder{1.0e-2, 5.0e1, 500};

    ofile << "#";
    for (auto& val : builder.get_xvals())
        ofile << left << setw(12) << setprecision(6) << val << "\t";
    ofile << endl;

    ofile << "#";
    vector<vector<double>>::iterator data_it{ data.begin() };
    for (; data_it<data.end(); ++data_it)
        ofile << left << setw(12) << setprecision(6) << (*data_it)[0] << "\t";
    ofile << endl;

    // Write out data
    data_it = data.begin();
    for (; data_it<data.end(); ++data_it)
    {
        // z_h, z_f, y0, y1, ...
        vector<double> yvec{};
        for (size_t i{2}; i<data_it->size(); ++i)
            yvec.push_back( (*data_it)[i] );
        builder.add_yvec(yvec);

        for (auto& val : builder.get_spectrum())
            ofile << left << setw(12) << setprecision(6) << val << "\t";
        ofile << endl;

        builder.reset_output();
    }
}
