// Focused regression for the local reduced-FH DC/BR response.
// SPDX-License-Identifier: GPL-3.0-or-later
#include "physical_consts.h"
double const_HI_A2s_1s = const_HI_A2s_1s_0;
double const_sigT = const_sigT_0;
double const_HeI_A2s_1s = const_HeI_A2s_1s_0;
#include "global_variables.h"
#include "global_variables.cpp"
#include "global_functions.cpp"
#include "initial_setup.cpp"
#include "ODE_defs_yn_T_aniso.hpp"
#include "FH_matrices.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
constexpr int order = 3;
constexpr int size = order + 3;

void require(bool condition, const char* message)
{
    if (!condition) throw std::runtime_error(message);
}

double peak(const vector<double>& v)
{
    double value = 0.0;
    for (double x : v)
    {
        require(std::isfinite(x), "Nonfinite test value");
        value = std::max(value, std::abs(x));
    }
    return value;
}

double relative_error(vector<double> actual, const vector<double>& expected, double floor)
{
    for (size_t i = 0; i < actual.size(); ++i) actual[i] -= expected[i];
    return peak(actual) / std::max(peak(expected), floor);
}

class Probe : public yn_T_aniso_system
{
public:
    using yn_T_aniso_system::yn_T_aniso_system;

    vector<double> rhs(double z, vector<double> state, int col = -1)
    {
        vector<double> result(state.size());
        _state.z = z;
        _state.y = state;
        def_ODE(state.size(), z, state.data(), result.data(), -1);
        _state.dy = result;
        if (col >= 0) def_ODE(state.size(), z, state.data(), result.data(), col);
        return result;
    }
};

yn_T_aniso_system_pars parameters(const string& mode, bool emission, bool scattering,
                                 bool approximate_los)
{
    yn_T_aniso_system_pars p;
    p.n_max = order;
    p.ell_max_T = p.ell_max_FH = p.ell_max_nu = 6;
    p.xc_treatment = mode;
    p.PS_tight_coupling = approximate_los;
    p.perturbed_therm_em = emission;
    p.perturbed_therm_sc = scattering;
    p.perturbed_heating = false;
    p.Potential_driving = p.Doppler_driving = false;
    return p;
}

vector<double> los(FH_solver& solver)
{
    vector<double> result;
    for (auto term : {T_corr, ::y, r1, r2, r3, r4, r5, r6, mu})
        result.push_back(solver.get_j_00_source(term));
    return result;
}

// Re-evaluate the existing homogeneous fits at displaced local T and n_i.
// The BR density factor removes the fitted adiabatic n_i ~ T^3 trajectory
// and restores the independently displaced density.
double local_turnover(xc_Imu_Jbb_treatment& rates, const string& mode, double z,
                      double temperature, double ions)
{
    const double local_z = (1.0 + z)*temperature - 1.0;
    if (mode == "xc_corr") return rates.get_x_crit(z, mode);
    if (mode == "xc_br" || mode == "xc_dc+xc_br")
    {
        const double br = rates.get_x_crit(local_z, "xc_br")*std::sqrt(ions/std::pow(temperature, 3));
        if (mode == "xc_br") return br;
        return std::hypot(rates.get_x_crit(local_z, "xc_dc_rel"), br);
    }
    return rates.get_x_crit(local_z, mode);
}

vector<double> independently_perturb(xc_Imu_Jbb_treatment& rates, const string& mode,
    const vector<vector<double>>& boost, double z, const vector<double>& mean,
    double theta, double delta_b, double psi, double step)
{
    auto shifted_input = mean;
    const auto boosted_input = M_dot_V(boost, mean);
    for (int row = 0; row < size; ++row)
        shifted_input[row] -= step*theta*boosted_input[row];
    const double rate = local_turnover(rates, mode, z, 1 + step*theta, 1 + step*delta_b);
    vector<double> collision(size, 0.0);
    collision.front() = rate*FH_constants::gamma_T*shifted_input.back();
    collision.back() = -rate*FH_constants::gamma_N*shifted_input.back();
    auto boosted_output = M_dot_V(boost, collision);
    for (int row = 0; row < size; ++row)
        collision[row] = (1 + step*(theta + delta_b + psi))*
                         (collision[row] + step*theta*boosted_output[row]);
    return collision;
}

vector<double> independent_response(xc_Imu_Jbb_treatment& rates, const string& mode,
    const vector<vector<double>>& boost, double z, const vector<double>& mean,
    double theta, double delta_b, double psi)
{
    constexpr double step = 1e-4;
    auto plus = independently_perturb(rates, mode, boost, z, mean, theta, delta_b, psi, step);
    const auto minus = independently_perturb(rates, mode, boost, z, mean, theta, delta_b, psi, -step);
    for (int n = 0; n < size; ++n) plus[n] = (plus[n] - minus[n])/(2*step);
    return plus;
}

void check(Cosmos& cosmos, xc_Imu_Jbb_treatment& rates, const string& mode,
           double z, bool scattering, bool approximate, std::array<double, 3>& maxima)
{
    auto* on = new Probe(&cosmos, .01, parameters(mode, true, scattering, approximate));
    auto* off = new Probe(&cosmos, .01, parameters(mode, false, scattering, approximate));
    FH_solver solver_on(on), solver_off(off);
    on->set_source(new No_Source(order));
    off->set_source(new No_Source(order));
    on->set_adiabatic(z + 1.0);
    off->set_adiabatic(z + 1.0);

    const auto indices = on->get_index_map();
    const int first_mean = indices.at("theta_bg");
    const int theta = indices.at("theta_0");
    const int baryons = indices.at("delta_b");
    const auto initial = on->get_state();
    vector<double> state(initial.size() - 1, 0.0);
    state[indices.at("phi")] = 0.07;
    state[theta] = -0.025;
    state[baryons] = 0.06;
    const vector<double> mean{2e-5, -1e-5, 5e-6, -4e-6, 7e-6, 3e-5};
    std::copy(mean.begin(), mean.end(), state.begin() + first_mean);

    const array<int, size> rows{indices.at("theta_corr_0"), indices.at("y_0_0"),
        indices.at("y_1_0"), indices.at("y_2_0"), indices.at("y_3_0"), indices.at("mu_0")};
    const auto boost = FH_read_MB_matrix(order);
    // Prime the background at a distinct redshift before evaluating the pair.
    on->rhs(z + 1.0, state);
    off->rhs(z + 1.0, state);
    const auto rhs_on = on->rhs(z, state);
    const auto rhs_off = off->rhs(z, state);
    const double clock = cosmos.dtau_deta(z)*cosmos.ThetaCMB(z)*cosmos.deta_dz(z);
    const double psi = on->get_psi();
    const auto response = independent_response(rates, mode, boost, z, mean, state[theta], state[baryons], psi);
    vector<double> observed(size);
    for (int n = 0; n < size; ++n)
    {
        require(rhs_on[first_mean+n] == rhs_off[first_mean+n], "Emission flag changed the background RHS");
        observed[n] = (rhs_on[rows[n]] - rhs_off[rows[n]]) / clock;
    }
    const double rhs_error = relative_error(observed, response, 1e-13);
    maxima[0] = std::max(maxima[0], rhs_error);
    if (rhs_error >= 2e-7)
        for (int n = 0; n < size; ++n)
            std::cerr << n << ": RHS raw " << rhs_on[rows[n]] << ' ' << rhs_off[rows[n]]
                      << " response " << observed[n] << ' ' << response[n] << '\n';
    require(rhs_error < 2e-7, "RHS disagrees with independently perturbed local operator");

    const double visibility = spline_cache::get_instance().g_visi(z);
    if (visibility > 1e-12)
    {
        rdistortion_converter converter(observer_basis);
        auto expected_los = converter.convert_w_theta(response);
        auto projected_on = los(solver_on);
        auto projected_off = los(solver_off);
        for (size_t n = 0; n < expected_los.size(); ++n)
        {
            expected_los[n] *= approximate ? 0.0 : cosmos.ThetaCMB(z);
            projected_on[n] = (projected_on[n] - projected_off[n]) / visibility;
        }
        const double los_error = relative_error(projected_on, expected_los, 1e-15);
        maxima[1] = std::max(maxima[1], los_error);
        require(los_error < 2e-6, "LOS disagrees with its prescribed emission response");
    }

    for (int col : {theta, baryons, first_mean, first_mean+1, first_mean+size-1})
    {
        const auto jac_on = on->rhs(z, state, col);
        const auto jac_off = off->rhs(z, state, col);
        auto state_plus = state, state_minus = state;
        const bool mean_column = col >= first_mean && col < first_mean+size;
        const double step = mean_column ? 1e-8 : 1e-6;
        state_plus[col] += step;
        state_minus[col] -= step;
        const auto on_plus = on->rhs(z, state_plus);
        const auto on_minus = on->rhs(z, state_minus);
        const auto off_plus = off->rhs(z, state_plus);
        const auto off_minus = off->rhs(z, state_minus);
        vector<double> analytic(size), finite_difference(size);
        for (int n = 0; n < size; ++n)
        {
            const int row = rows[n];
            analytic[n] = (jac_on[row] - jac_off[row])/clock;
            finite_difference[n] = ((on_plus[row]-off_plus[row]) -
                                    (on_minus[row]-off_minus[row]))/(2*step*clock);
        }
        const double error = relative_error(analytic, finite_difference, 1e-5);
        maxima[2] = std::max(maxima[2], error);
        require(error < 2e-5, "Emission Jacobian disagrees with RHS differences");

        vector<double> expected;
        if (mean_column)
        {
            vector<double> unit(size, 0.0);
            unit[col-first_mean] = 1.0;
            expected = independent_response(rates, mode, boost, z, unit, state[theta], state[baryons], psi);
        }
        else
        {
            expected = independent_response(rates, mode, boost, z, mean,
                                            col == theta, col == baryons, 0.0);
        }
        // Isolating emission subtracts the ordinary Jacobian entries, which
        // can be much larger in the G row at low redshift.
        for (int n = 0; n < size; ++n)
        {
            const int row = rows[n];
            const double rounding = 16*std::numeric_limits<double>::epsilon()*
                (std::abs(jac_on[row]) + std::abs(jac_off[row]));
            const double scale = std::abs(clock)*std::max(peak(expected), 1e-13);
            require(std::abs(analytic[n] - expected[n])*std::abs(clock) < rounding + 2e-7*scale,
                    "Emission Jacobian disagrees with independent local response");
        }
    }
}
} // namespace

int main(int argc, char** argv)
{
    if (argc > 2) return 2;
    Cosmos_parameters cp;
    cp.Nnu = 3.046;
    cp.Rec.reion_model = 0;
    cp.Rec.include_CF = 1;
    cp.Rec.eval_ion_Tr = 1;
    Cosmos cosmos(cp);
    cosmos.init_splines();
    spline_cache::get_instance().initialise(cosmos);
    xc_Imu_Jbb_treatment rates;
    rates.init(cosmos);

    std::array<double, 3> maxima{};
    int passed = 0;
    for (const string mode : {"xc_dc", "xc_dc_rel", "xc_br", "xc_dc+xc_br", "xc_corr", "no_emission"})
    {
        if (argc == 2 && mode != argv[1]) continue;
        for (double z : {1070.0, 2e5, 1e6})
            for (bool scattering : {false, true})
                for (bool approximate : {false, true})
                {
                    try
                    {
                        check(cosmos, rates, mode, z, scattering, approximate, maxima);
                        ++passed;
                    }
                    catch (const std::runtime_error& error)
                    {
                        std::cerr << mode << " z=" << z << " scattering=" << scattering
                                  << " approximate=" << approximate << ": " << error.what()
                                  << "\nErrors: " << maxima[0] << ' ' << maxima[1] << ' ' << maxima[2] << '\n';
                        return 1;
                    }
                }
    }
    if (passed == 0) return 2;
    std::cout << passed << " mode/redshift/scattering/LOS cases passed\n"
              << "Maximum scaled errors (RHS, LOS, Jacobian): " << maxima[0] << ' '
              << maxima[1] << ' ' << maxima[2] << '\n';
}
