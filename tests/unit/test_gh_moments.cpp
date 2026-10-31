#include "../../src/theory/gh_moments.hpp"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

using grass::gh::Coefficients;
struct Fixture {
    int n=1601, power=1;
    double re=1.9, mass=.73;
    std::vector<double> s, rho, omega, gamma;
    double moments[3], spread[3], coefficients[7];
    int nodes=0;
    explicit Fixture(Coefficients c, int radial_power=1):power(radial_power),
        s(n),rho(3*n),omega(3*n),gamma(3*n) {
        const long double pi=std::acos(-1.L);
        for (int i=0;i<n;++i) {
            s[i]=static_cast<double>(i)/(n-1);
            if (i==0 || i==n-1) continue;
            const auto r=std::pow(static_cast<long double>(s[i])/(1-s[i]),power);
            const auto rm=r*re/mass;
            const auto tail=1+.2L/r-.15L/(r*r)+.07L/(r*r*r);
            rho[i]=2*c[0]*tail/rm;
            omega[n+i]=4*c[1]*tail*re/(mass*std::pow(rm,3));
            rho[n+i]=-2*c[2]*tail/std::pow(rm,3);
            rho[2*n+i]=-2*c[3]*tail/std::pow(rm,5);
            gamma[n+i]=-pi*c[4]*tail/(2*rm*rm);
            gamma[2*n+i]=-3*pi*c[5]*tail/(2*std::pow(rm,4));
            omega[2*n+i]=12*c[6]*tail*re/(mass*std::pow(rm,5));
        }
    }
    int run(double lo=10, double hi=80, int degree=3) {
        return grass_gh_moments(n,3,power,re,mass,s.data(),rho.data(),omega.data(),gamma.data(),
            lo,hi,degree,moments,spread,coefficients,&nodes);
    }
};
void require(bool condition, const char* message) {
    if (!condition) { std::cerr<<"FAIL: "<<message<<'\n'; std::exit(1); }
}
void close(long double actual, long double expected, const char* message) {
    require(std::abs(actual-expected)<2.e-10L*(1+std::abs(expected)),message);
}
Coefficients kerr(long double m, long double chi) {
    const auto a=m*chi;
    return {m,m*a,2*m*a*a/3,-8*m*std::pow(a,4)/35,
        -(m*m-a*a)/4,0,-4*m*std::pow(a,3)/15};
}
int main() {
    for (int power:{1,2}) for (long double chi:{-.9L,-.3L,0.L,.3L,.9L}) {
        const long double m=1.3L,a=m*chi;
        Fixture f(kerr(m,chi),power);
        require(f.run()==0,"Kerr extraction status");
        close(f.moments[0],-m*a*a,"Kerr M2 including sign");
        close(f.moments[1],-m*a*a*a,"Kerr S3 including stored r_e");
        close(f.moments[2],m*std::pow(a,4),"Kerr M4 cancellations");
        for (int k=0;k<7;++k) close(f.coefficients[k],kerr(m,chi)[k],"Kerr coefficient");
        for (double v:f.spread) require(v<2.e-10,"exact polynomial spread");
        f.re*=7; f.mass*=7;
        require(f.run()==0,"unit rescaling status");
        close(f.moments[0],-m*a*a,"unit rescaling");
    }
    // Nonzero B2 exercises the term absent in Kerr. Independent hand-substitution:
    // M=1,J=.5,nu20=2,nu40=-3,B0=-.2,B2=.01,omega30=-.4.
    Coefficients stellar={1,.5,2,-3,-.2,.01,-.4};
    Fixture f(stellar);
    require(f.run()==0,"general extraction");
    close(f.moments[0],-31.L/15,"general M2");
    close(f.moments[1],-33.L/50,"general S3");
    close(f.moments[2],2893.L/750,"general M4 including B2");
    // Deliberately omitted quartic term must be visible in the sensitivity.
    for (int i=0;i<f.n;++i) if (f.s[i]>0 && f.s[i]<1) {
        const double r=f.s[i]/(1-f.s[i]);
        f.rho[f.n+i]*=1+1/std::pow(r,4);
    }
    require(f.run()==0 && f.spread[0]>1.e-7,"fit sensitivity detects truncation");
    require(f.run(0,80)==1,"invalid inner radius");
    require(f.run(10,20)==1,"diagnostic window must exist");
    require(f.run(10,80,9)==1,"invalid degree");
    f.mass=0; require(f.run()==1,"zero mass");
    f.mass=-1; require(f.run()==1,"negative mass");
    f.mass=std::numeric_limits<double>::infinity(); require(f.run()==1,"infinite mass");
    f.mass=.73; f.re=std::numeric_limits<double>::quiet_NaN(); require(f.run()==1,"NaN radius");
    f.re=1.9; f.n=0; require(f.run()==1,"empty input");
    f.n=1; require(f.run()==2,"scalar input insufficient");
    f.n=1601;
    require(f.run(700,1500)==2,"sparse outer window");
    f.s[50]=std::numeric_limits<double>::quiet_NaN(); require(f.run()==1,"NaN coordinate");
    f.s[50]=f.s[49]; require(f.run()==1,"duplicate coordinate");
    Fixture bad(stellar);
    bad.rho[1500]=std::numeric_limits<double>::infinity(); require(bad.run()==4,"infinite selected coefficient");
    bad.rho[1500]=std::numeric_limits<double>::quiet_NaN(); require(bad.run()==4,"NaN selected coefficient");
    Fixture rank(stellar); rank.n=10;
    for (int i=0;i<9;++i) rank.s[i]=.955+i*std::numeric_limits<double>::epsilon();
    rank.s[9]=.98;
    require(rank.run()==3,"rank-deficient fit");
    require(grass_gh_moments(0,0,1,1,1,nullptr,nullptr,nullptr,nullptr,10,80,3,
        nullptr,nullptr,nullptr,nullptr)==1,"null pointers");
    require(std::isnan(bad.moments[0]) && std::isnan(bad.spread[0]),"failure cannot retain old moments");
    std::cout<<"PASS: Kerr/Schwarzschild, signs, B2, units, fit sensitivity, invalid inputs and rank failure\n";
}
