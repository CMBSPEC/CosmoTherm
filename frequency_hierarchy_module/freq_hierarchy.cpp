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

void simple_greens_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double mu{ state[1] };
    double theta{ state[2] };
    double xc{ get_x_crit(z) };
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
    double xc{ get_x_crit(z) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    if (col < 0)
    {
        f[0] = 7.871373194658834*y - 143.83261021473638*y1 + heating->eval(z)/(-jacobian)/4.0;
        f[1] = 2.122673027943219*y - 26.12543486080173*y1;
        f[2] = 3.4698143126809713*y + 220.35628903368578*y1 - FH_constants::gamma_N*xc*mu;
        f[3] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    }
    else if (col == 0)
    {
        f[0] = 7.871373194658834;
        f[1] = 2.122673027943219;
        f[2] = 3.4698143126809713;
    }
    else if (col == 1)
    {
        f[0] = -143.83261021473638;
        f[1] = -26.12543486080173;
        f[2] = +220.35628903368578;
    }
    else if (col == 2)
    {
        f[2] = - FH_constants::gamma_N*xc*mu;
        f[3] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc;
    }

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
    double xc{ get_x_crit(z) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    if (col < 0)
    {
        f[0] = 9.81459003038913377214343358*y - 40.12687916498841587779973658*y1 + 125.2437731400362987765795629*y2 - 7001.12966082743657831000535*y3 + heating->eval(z)/(-jacobian)/4.0;
        f[1] = 2.79631086077059757125756494*y + 3.04625373445704200948031075*y1 - 35.682805489313289810485553*y2 - 2835.60211109372266597764943*y3;
        f[2] = 0.1000589372965836236155290116*y + 3.25737065309536964440463337*y1 - 2.06123935968180823254930322*y2 - 673.790687470727414344310824*y3;
        f[3] = 0.0051311931159159756794698676*y + 0.0265273309279828015991115493*y1 + 3.70665163869548264785121542*y2 - 80.3996846568930073332195677*y3;
        f[4] = 0.549655894408987835284418097*y + 10.59856574765340524319136344*y1 + 12.49688615354454993351792658*y2 + 7248.6391996271743463207079*y3 - FH_constants::gamma_N*xc*mu;
        f[5] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    }
    else if (col == 0)
    {
        f[0] = 9.81459003038913377214343358;
        f[1] = 2.79631086077059757125756494;
        f[2] = 0.1000589372965836236155290116;
        f[3] = 0.0051311931159159756794698676;
        f[4] = 0.549655894408987835284418097;
    }
    else if (col == 1)
    {
        f[0] = -40.12687916498841587779973658;
        f[1] = +3.04625373445704200948031075;
        f[2] = +3.25737065309536964440463337;
        f[3] = +0.0265273309279828015991115493;
        f[4] = +10.59856574765340524319136344;
    }
    else if (col == 2)
    {
        f[0] = +125.2437731400362987765795629;
        f[1] = -35.682805489313289810485553;
        f[2] = -2.06123935968180823254930322;
        f[3] = +3.70665163869548264785121542;
        f[4] = +12.49688615354454993351792658;
    }
    else if (col == 3)
    {
        f[0] = -7001.12966082743657831000535;
        f[1] = -2835.60211109372266597764943;
        f[2] = -673.790687470727414344310824;
        f[3] = -80.3996846568930073332195677;
        f[4] = +7248.6391996271743463207079;
    }
    else if (col == 4)
    {
        f[4] = - FH_constants::gamma_N*xc*mu;
        f[5] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc;
    }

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
    double xc{ get_x_crit(z) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    if (col < 0)
    {
        f[0] = 10.362912784033742*y - 29.483269331264193*y1 + 123.52887673330204*y2 - 1192.1419623180202*y3 + 8180.8332091106695*y4 - 465251.4139894455*y5 + heating->eval(z)/(-jacobian)/4.0;
        f[1] = 3.0574482731386126*y + 8.661199399486732*y1 - 31.977301814618805*y2 - 214.959449419869*y3 + 1755.1093108717503*y4 - 266250.14425253845*y5;
        f[2] = 0.1614656544502656*y + 4.717854324311888*y1 - 0.029215821110436604*y2 - 94.98395643078895*y3 + 437.2140821916504*y4 - 83644.57185784123*y5;
        f[3] = 0.013024999330801099*y + 0.24075706630731225*y1 + 4.187249247316402*y2 - 13.070974083820087*y3 + 25.554307225921722*y4 - 16122.201461178669*y5;
        f[4] = 0.0005351124404652835*y + 0.017659135450494298*y1 + 0.05856136001364164*y2 + 3.7260278560452207*y3 - 0.22261600520813046*y4 - 2049.8836822347316*y5;
        f[5] = 7.152048998872095e-6*y + 0.0005970664679915527*y1 + 0.0037732898559501874*y2 - 0.04666763560788501*y3 + 5.837143285182802*y4 - 163.29699407721628*y5;
        f[6] = -0.07079085673278988*y + 0.7928133508073278*y1 + 32.97405972051305*y2 + 77.62070931207955*y3 - 2723.5563511290325*y4 + 360233.27875728905*y5 - FH_constants::gamma_N*xc*mu;
        f[7] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    }
    else if (col == 0)
    {
        f[0] = 10.362912784033742;
        f[1] = 3.0574482731386126;
        f[2] = 0.1614656544502656;
        f[3] = 0.013024999330801099;
        f[4] = 0.0005351124404652835;
        f[5] = 7.152048998872095e-6;
        f[6] = -0.07079085673278988;
    }
    else if (col == 1)
    {
        f[0] = -29.483269331264193;
        f[1] = +8.661199399486732;
        f[2] = +4.717854324311888;
        f[3] = +0.24075706630731225;
        f[4] = +0.017659135450494298;
        f[5] = +0.0005970664679915527;
        f[6] = +0.7928133508073278;
    }
    else if (col == 2)
    {
        f[0] = +123.52887673330204;
        f[1] = -31.977301814618805;
        f[2] = -0.029215821110436604;
        f[3] = +4.187249247316402;
        f[4] = +0.05856136001364164;
        f[5] = +0.0037732898559501874;
        f[6] = +32.97405972051305;
    }
    else if (col == 3)
    {
        f[0] = -1192.1419623180202;
        f[1] = -214.959449419869;
        f[2] = -94.98395643078895;
        f[3] = -13.070974083820087;
        f[4] = +3.7260278560452207;
        f[5] = -0.04666763560788501;
        f[6] = +77.62070931207955;
    }
    else if (col == 4)
    {
        f[0] = +8180.8332091106695;
        f[1] = +1755.1093108717503;
        f[2] = +437.2140821916504;
        f[3] = +25.554307225921722;
        f[4] = -0.22261600520813046;
        f[5] = +5.837143285182802;
        f[6] = -2723.5563511290325;
    }
    else if (col == 5)
    {
        f[0] = -465251.4139894455;
        f[1] = -266250.14425253845;
        f[2] = -83644.57185784123;
        f[3] = -16122.201461178669;
        f[4] = -2049.8836822347316;
        f[5] = -163.29699407721628;
        f[6] = +360233.27875728905;
    }
    else if (col == 6)
    {
        f[6] = - FH_constants::gamma_N*xc*mu;
        f[7] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc;
    }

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
    double xc{ get_x_crit(z) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    if (col < 0)
    {
        f[0] = 10.23989642222389838834073*y - 28.24476671956564127114381*y1 + 177.35349141183495778285355*y2 - 1132.524862611016399139771*y3 + 2737.45884700704818247858*y4 - 3231.1864170929040244391*y5 + 321984.937264721946261825*y6 - 4.02146663962688217629213e7*y7 + heating->eval(z)/(-jacobian)/4.0;
        f[1] = 2.97284907782767170050169*y + 9.31066908286226173605009*y1 + 4.18893517380271535245847*y2 - 141.46125902012376357609*y3 - 1946.14109157721499692139*y4 + 14559.2865383309183643225*y5 + 177069.069601200032495702*y6 - 2.94867659432422252815692e7*y7;
        f[2] = 0.131696618644229264670099*y + 4.88835527559582408030881*y1 + 12.4533743123163153227218*y2 - 59.795709724771625548705*y3 - 853.086696504191346218681*y4 + 4572.14819014221460554173*y5 + 80029.164026341647519796*y6 - 1.15251106135997396213476e7*y7;
        f[3] = 0.00656015540075914870533545*y + 0.265520567859347831316251*y1 + 6.84655719233306052757899*y2 - 3.45869859947278394881591*y3 - 252.097856627989361035839*y4 + 796.636854620677985907303*y5 + 21883.4452780045807536242*y6 - 2.87012033910991872831339e6*y7;
        f[4] = -0.000388160033733643901692496*y + 0.0193456545622293488878041*y1 + 0.430580360011836524516916*y2 + 5.39607359706169432244087*y3 - 39.4894137205805142542631*y4 + 28.6146450488582193157276*y5 + 3935.18779495509701704202*y6 - 490978.240932831873334684*y7;
        f[5] = -0.0000791412417705447890840152*y + 0.000536203715543618207004472*y1 + 0.0376264575358153934494156*y2 + 0.144530687079365164661391*y3 + 2.21266437197167265362223*y4 - 8.91980224350659354291278*y5 + 422.960566671860527026353*y6 - 58907.1016749426674245139*y7;
        f[6] = -4.98923592239478299871307e-6*y - 0.0000193184037909488170545294*y1 + 0.00189095456555171108644106*y2 + 0.0135932722609650209826265*y3 - 0.206261561442275065434347*y4 + 6.04124491431574541827216*y5 + 20.3196934066130348162229*y6 - 4977.06991261504758810762*y7;
        f[7] = -1.32352570030894008117233e-7*y - 1.66259736212969675671684e-6*y1 + 0.0000453330966684034275319167*y2 + 0.000545402923689715183857845*y3 - 0.00523170409644825341285236*y4 - 0.0497121663319112517484405*y5 + 8.83166893284099494725266*y6 - 287.403753062519590136821*y7;
        f[8] = 0.00448053090259015722108425*y - 0.473152084410135990025878*y1 - 2.09410313249133768779851*y2 + 122.792225829849582602004*y3 + 713.16121446073536294294*y4 - 15238.7578830503937824771*y5 - 36207.7825274984626863837*y6 + 2.25701001117095658567793e7*y7 - FH_constants::gamma_N*xc*mu;
        f[9] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    }
    else if (col == 0)
    {
        f[0] = 10.23989642222389838834073;
        f[1] = 2.97284907782767170050169;
        f[2] = 0.131696618644229264670099;
        f[3] = 0.00656015540075914870533545;
        f[4] = -0.000388160033733643901692496;
        f[5] = -0.0000791412417705447890840152;
        f[6] = -4.98923592239478299871307e-6;
        f[7] = -1.32352570030894008117233e-7;
        f[8] = 0.00448053090259015722108425;
    }
    else if (col == 1)
    {
        f[0] = -28.24476671956564127114381;
        f[1] = +9.31066908286226173605009;
        f[2] = +4.88835527559582408030881;
        f[3] = +0.265520567859347831316251;
        f[4] = +0.0193456545622293488878041;
        f[5] = +0.000536203715543618207004472;
        f[6] = -0.0000193184037909488170545294;
        f[7] = -1.66259736212969675671684e-6;
        f[8] = -0.473152084410135990025878;
    }
    else if (col == 2)
    {
        f[0] = +177.35349141183495778285355;
        f[1] = +4.18893517380271535245847;
        f[2] = +12.4533743123163153227218;
        f[3] = +6.84655719233306052757899;
        f[4] = +0.430580360011836524516916;
        f[5] = +0.0376264575358153934494156;
        f[6] = +0.00189095456555171108644106;
        f[7] = +0.0000453330966684034275319167;
        f[8] = -2.09410313249133768779851;
    }
    else if (col == 3)
    {
        f[0] = -1132.524862611016399139771;
        f[1] = -141.46125902012376357609;
        f[2] = -59.795709724771625548705;
        f[3] = -3.45869859947278394881591;
        f[4] = +5.39607359706169432244087;
        f[5] = +0.144530687079365164661391;
        f[6] = +0.0135932722609650209826265;
        f[7] = +0.000545402923689715183857845;
        f[8] = +122.792225829849582602004;
    }
    else if (col == 4)
    {
        f[0] = +2737.45884700704818247858;
        f[1] = -1946.14109157721499692139;
        f[2] = -853.086696504191346218681;
        f[3] = -252.097856627989361035839;
        f[4] = -39.4894137205805142542631;
        f[5] = +2.21266437197167265362223;
        f[6] = -0.206261561442275065434347;
        f[7] = -0.00523170409644825341285236;
        f[8] = +713.16121446073536294294;
    }
    else if (col == 5)
    {
        f[0] = -3231.1864170929040244391;
        f[1] = +14559.2865383309183643225;
        f[2] = +4572.14819014221460554173;
        f[3] = +796.636854620677985907303;
        f[4] = +28.6146450488582193157276;
        f[5] = -8.91980224350659354291278;
        f[6] = +6.04124491431574541827216;
        f[7] = -0.0497121663319112517484405;
        f[8] = -15238.7578830503937824771;
    }
    else if (col == 6)
    {
        f[0] = +321984.937264721946261825;
        f[1] = +177069.069601200032495702;
        f[2] = +80029.164026341647519796;
        f[3] = +21883.4452780045807536242;
        f[4] = +3935.18779495509701704202;
        f[5] = +422.960566671860527026353;
        f[6] = +20.3196934066130348162229;
        f[7] = +8.83166893284099494725266;
        f[8] = -36207.7825274984626863837;
    }
    else if (col == 7)
    {
        f[0] = -4.02146663962688217629213e7;
        f[1] = -2.94867659432422252815692e7;
        f[2] = -1.15251106135997396213476e7;
        f[3] = -2.87012033910991872831339e6;
        f[4] = -490978.240932831873334684;
        f[5] = -58907.1016749426674245139;
        f[6] = -4977.06991261504758810762;
        f[7] = -287.403753062519590136821;
        f[8] = +2.25701001117095658567793e7;
    }
    else if (col == 8)
    {
        f[8] = - FH_constants::gamma_N*xc*mu;
        f[9] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc;
    }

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
    frequency_builder builder{1.0e-2, 5.0e1, 264};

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

    if (event == solver_finished)
    {
        for (auto& val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
    }

    else if (event == solver_destroyed)
    {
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

    if (event == solver_finished)
    {
        for (auto& val : subjects[subject_id]->get_state())
            final_states[subject_id].push_back(val);
    }

    else if (event == solver_destroyed)
    {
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

    frequency_builder builder{1.0e-3, 5.0e2, 1000};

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
