#pragma once
#include <array>

namespace grass::gh {
// Coefficients scaled by powers of the supplied mass: M, J, nu20, nu40,
// B0, B2, omega30. B2 multiplies U2(mu)=4 mu^2-1; omega30 multiplies P3'.
using Coefficients = std::array<long double, 7>;
using Moments = std::array<long double, 3>;
Moments convert(const Coefficients& coefficients);
}

// Column-major native Green coefficients, including the stored r_e*omega.
// status: 0 success; 1 invalid input; 2 insufficient nodes; 3 rank failure;
// 4 nonfinite data/result; 5 allocation/unexpected failure. Outputs start NaN.
extern "C" int grass_gh_moments(int n, int modes, int radial_power,
    double re, double mass, const double* s, const double* rho,
    const double* omega, const double* gamma, double rmin, double rmax,
    int degree, double* moments, double* spread, double* coefficients,
    int* nodes) noexcept;
