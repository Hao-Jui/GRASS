#include "gh_moments.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace grass::gh {
Moments convert(const Coefficients& c) {
    // Yagi et al., arXiv:1403.6243v2, Eqs. (60)--(65), expressed in
    // one common mass unit. Use fitted M,J inside the nonlinear identities.
    const auto [m,j,q2,q4,b0,b2,w2] = c;
    return {-q2 - 4*b0*m/3 - m*m*m/3,
            3*w2/2 - 12*b0*j/5 - 3*m*m*j/5,
            19*std::pow(m,5)/105 - 6*m*j*j/35 + 32*b0*m*m*m/21
            + 8*q2*m*m/7 + 16*b0*b0*m/5 + 24*b0*q2/7
            - q4 - 64*b2*m/35};
}
namespace {
using Row = std::array<long double,8>;
struct Failure { int status; };

// Least squares in a shifted Legendre basis, with twice-reorthogonalised QR.
// The endpoint value is extrapolated to inverse radius zero. Never form A^T A.
Coefficients fit(const std::vector<Row>& data, double lo, double hi,
                 int degree, int& nodes) {
    std::vector<Row> rows;
    for (const auto& row : data)
        if (row[0] >= 1/hi && row[0] <= 1/lo) rows.push_back(row);
    nodes = static_cast<int>(rows.size());
    if (nodes < degree+3) throw Failure{2};
    const auto bounds = std::minmax_element(rows.begin(), rows.end(),
        [](const Row& a, const Row& b) { return a[0]<b[0]; });
    const long double xmin=(*bounds.first)[0], xmax=(*bounds.second)[0];
    if (!(xmax>xmin)) throw Failure{3};
    const auto mapped = [=](long double x) { return (2*x-xmin-xmax)/(xmax-xmin); };
    const int p=degree+1;
    std::vector<std::vector<long double>> q(p, std::vector<long double>(nodes));
    std::vector<std::vector<long double>> r(p, std::vector<long double>(p,0));
    for (int i=0;i<nodes;++i) {
        const auto z=mapped(rows[i][0]);
        q[0][i]=1;
        if (p>1) q[1][i]=z;
        for (int k=2;k<p;++k)
            q[k][i]=((2*k-1)*z*q[k-1][i]-(k-1)*q[k-2][i])/k;
    }
    for (int k=0;k<p;++k) {
        for (int pass=0;pass<2;++pass)
            for (int j=0;j<k;++j) {
                long double dot=0;
                for (int i=0;i<nodes;++i) dot+=q[j][i]*q[k][i];
                r[j][k]+=dot;
                for (int i=0;i<nodes;++i) q[k][i]-=dot*q[j][i];
            }
        long double norm=0;
        for (auto v:q[k]) norm+=v*v;
        r[k][k]=std::sqrt(norm);
        if (r[k][k]<1.e-14L*std::sqrt(static_cast<long double>(nodes))) throw Failure{3};
        for (auto& v:q[k]) v/=r[k][k];
    }
    std::vector<long double> endpoint(p,1);
    const auto z=mapped(0);
    if (p>1) endpoint[1]=z;
    for (int k=2;k<p;++k)
        endpoint[k]=((2*k-1)*z*endpoint[k-1]-(k-1)*endpoint[k-2])/k;
    Coefficients result{};
    for (int col=0;col<7;++col) {
        std::vector<long double> a(p,0);
        for (int k=0;k<p;++k)
            for (int i=0;i<nodes;++i) a[k]+=q[k][i]*rows[i][col+1];
        for (int k=p-1;k>=0;--k) {
            for (int j=k+1;j<p;++j) a[k]-=r[k][j]*a[j];
            a[k]/=r[k][k];
        }
        for (int k=0;k<p;++k) result[col]+=a[k]*endpoint[k];
        if (!std::isfinite(result[col])) throw Failure{4};
    }
    if (!(result[0]>0)) throw Failure{4};
    return result;
}
}
}

extern "C" int grass_gh_moments(int n, int modes, int radial_power,
    double re, double mass, const double* s, const double* rho,
    const double* omega, const double* gamma, double rmin, double rmax,
    int degree, double* moments, double* spread, double* coefficients,
    int* nodes) noexcept {
    const double nan=std::numeric_limits<double>::quiet_NaN();
    if (!moments || !spread || !coefficients || !nodes) return 1;
    std::fill_n(moments,3,nan); std::fill_n(spread,3,nan);
    std::fill_n(coefficients,7,nan); *nodes=0;
    if (n<1 || modes<3 || radial_power<1 || radial_power>8 || !s || !rho || !omega || !gamma
        || !std::isfinite(re) || re<=0 || !std::isfinite(mass) || mass<=0
        || !std::isfinite(rmin) || !std::isfinite(rmax) || rmin<=1 || rmax<=2*rmin
        || degree<1 || degree>8) return 1;
    try {
        using namespace grass::gh;
        std::vector<Row> data;
        const long double scale=static_cast<long double>(re)/mass;
        const long double pi=std::acos(-1.L);
        double previous=-1;
        for (int i=0;i<n;++i) {
            if (!std::isfinite(s[i]) || s[i]<0 || s[i]>1 || s[i]<=previous) throw Failure{1};
            previous=s[i];
            if (s[i]==0 || s[i]==1) continue;
            const auto radius=std::pow(static_cast<long double>(s[i])/(1-s[i]),radial_power);
            if (radius<rmin || radius>rmax) continue;
            const auto rm=radius*scale;
            // D_omega is the numerator of hat(omega)=r_e*omega_code.
            Row row={1/radius, rho[i]*rm/2,
                omega[n+i]*std::pow(rm,3)*mass/(4*re),
                -rho[n+i]*std::pow(rm,3)/2, -rho[2*n+i]*std::pow(rm,5)/2,
                -2*gamma[n+i]*rm*rm/pi,
                -2*gamma[2*n+i]*std::pow(rm,4)/(3*pi),
                omega[2*n+i]*std::pow(rm,5)*mass/(12*re)};
            for (auto value:row) if (!std::isfinite(value)) throw Failure{4};
            data.push_back(row);
        }
        const auto c=fit(data,rmin,rmax,degree,*nodes);
        const auto base=convert(c);
        int unused=0;
        const auto higher=convert(fit(data,rmin,rmax,degree+1,unused));
        const auto outer=convert(fit(data,2*rmin,rmax,degree,unused));
        for (int k=0;k<3;++k) {
            const auto sensitivity=std::max(std::abs(base[k]-higher[k]),std::abs(base[k]-outer[k]));
            if (!std::isfinite(static_cast<double>(base[k])) || !std::isfinite(static_cast<double>(sensitivity)))
                throw Failure{4};
        }
        for (int k=0;k<3;++k) {
            moments[k]=static_cast<double>(base[k]);
            spread[k]=static_cast<double>(std::max(std::abs(base[k]-higher[k]),std::abs(base[k]-outer[k])));
        }
        for (int k=0;k<7;++k) coefficients[k]=static_cast<double>(c[k]);
        return 0;
    } catch (const grass::gh::Failure& e) { return e.status; }
      catch (...) { return 5; }
}
