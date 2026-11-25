// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <array>
#include <cmath>

namespace FH_bessel_detail
{
class SmallXSeries
{
    int ell;
    double log_normalization;
    double normalization;
    double spin_factor;
    std::array<double, 16> coefficients{};

public:
    // For ell >= 2, spherical j_ell(x) = x^ell/(2ell+1)!! times
    // the even-power series below. Store the log for high orders.
    explicit SmallXSeries(int l)
        : ell(l),
          log_normalization(l*std::log(2.0)+std::lgamma(l+1.0)-std::lgamma(2.0*l+2.0)),
          normalization(std::exp(log_normalization)),
          spin_factor(std::sqrt(3.0/8.0*(l+2.0)*(l+1.0)*l*(l-1.0)))
    {
        coefficients[0]=1.0;
        for (int k=1; k<static_cast<int>(coefficients.size()); ++k)
            coefficients[k]=-coefficients[k-1]/(2.0*k*(2.0*l+2.0*k+1.0));
    }

    // Slots: j_ell, j'_ell, j_ell_20, j_ell_22, e_ell_2, b_ell_2.
    // Take out x^(ell-2) before constructing combinations involving 1/x^2.
    std::array<double, 6> eval(double x) const
    {
        if (x==0.0)
        {
            if (ell==2) return {0.0, 0.0, 0.2, 0.2, 0.2, 0.0};
            return {};
        }
        const double x2=x*x;
        double value=0.0, derivative=0.0;
        for (int k=static_cast<int>(coefficients.size())-1; k>=0; --k)
        {
            value=value*x2+coefficients[k];
            derivative=derivative*x2+(ell+2.0*k)*coefficients[k];
        }
        const double base=ell<=100 ? normalization*std::pow(x, ell-2)
                                   : std::exp(log_normalization+(ell-2)*std::log(x));
        return {base*x2*value,
                base*x*derivative,
                base*((1.5*ell*(ell+1.0)-x2)*value-3.0*derivative),
                base*spin_factor*value,
                base*0.25*((ell*(ell+1.0)+2.0-2.0*x2)*value+2.0*derivative),
                base*x*(value+0.5*derivative)};
    }
};
}
