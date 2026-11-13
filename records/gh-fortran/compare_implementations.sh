#!/bin/sh
# Disposable comparison evidence, not a production build dependency.
# Estimated peak <512 MiB; sequential compilation and small fixtures only.
set -eu
root=$(git rev-parse --show-toplevel)
task_dir=$(mktemp -d /private/tmp/grass-gh-comparison.XXXXXX)
trap 'rm -rf "$task_dir"' EXIT HUP INT TERM
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p "$task_dir/oracle/src/theory" "$task_dir/oracle/tests/unit" "$task_dir/current"
cd "$root"
git show e8f49a3:src/theory/gh_moments.cpp > "$task_dir/oracle/src/theory/gh_moments.cpp"
git show e8f49a3:src/theory/gh_moments.hpp > "$task_dir/oracle/src/theory/gh_moments.hpp"
git show e8f49a3:tests/unit/test_gh_moments.cpp > "$task_dir/oracle/tests/unit/test_gh_moments.cpp"
git archive HEAD CMakeLists.txt Makefile src tests eos/MPA1.dat | tar -x -C "$task_dir/current"
cat > "$task_dir/oracle/oracle.cpp" <<'CPP'
#define main original_test_main
#include "tests/unit/test_gh_moments.cpp"
#undef main
#include <fstream>
#include <iomanip>
#include <cfloat>
int main(int argc, char** argv) {
  if (argc!=2) return 1;
  std::ofstream out(argv[1]);
  out<<std::setprecision(17)<<std::scientific;
  int id=0;
  auto save=[&](Fixture& f,double lo=10,double hi=80,int degree=3) {
    const int status=f.run(lo,hi,degree);
    out<<++id<<' '<<f.n<<' '<<f.power<<' '<<degree<<' '<<status<<' '<<f.nodes<<'\n';
    out<<f.re<<' '<<f.mass<<' '<<lo<<' '<<hi<<'\n';
    for(double x:f.moments) out<<x<<' ';
    for(double x:f.spread) out<<x<<' ';
    for(double x:f.coefficients) out<<x<<' ';
    out<<'\n';
    for(int i=0;i<f.n;++i) {
      out<<f.s[i]<<' ';
      for(auto* field:{&f.rho,&f.omega,&f.gamma})
        for(int k=0;k<3;++k) out<<(*field)[k*1601+i]<<' ';
      out<<'\n';
    }
  };
  for(int p:{1,2,8}) for(long double chi:{-.9L,-.3L,0.L,.3L,.9L}) {
    Fixture f(kerr(1.3L,chi),p); save(f);
    f.re*=7; f.mass*=7; save(f);
  }
  Fixture f({1,.5,2,-3,-.2,.01,-.4});
  save(f); save(f,10,80,1); save(f,10,80,8);
  for(int i=1;i<f.n-1;++i) {
    const double radius=f.s[i]/(1-f.s[i]);
    f.rho[f.n+i]*=1+1/std::pow(radius,4);
  }
  save(f); save(f,700,1500); save(f,0,80); save(f,10,20); save(f,10,80,9);
  f.mass=0; save(f); f.mass=-1; save(f);
  f.mass=std::numeric_limits<double>::infinity(); save(f);
  f.mass=.73; f.re=std::numeric_limits<double>::quiet_NaN(); save(f);
  Fixture rank({1,.5,2,-3,-.2,.01,-.4});
  for(int i=0;i<rank.n;++i) rank.s[i]=.955+i*std::numeric_limits<double>::epsilon();
  rank.s.back()=.98; save(rank);
  Fixture bad({1,.5,2,-3,-.2,.01,-.4});
  bad.rho[1500]=std::numeric_limits<double>::infinity(); save(bad);
  bad.rho[1500]=std::numeric_limits<double>::quiet_NaN(); save(bad);
  bad.s[50]=bad.s[49]; save(bad);
  if(!out) return 2;
  std::cout<<"C++ oracle cases="<<id<<" LDBL_MANT_DIG="<<LDBL_MANT_DIG<<'\n';
}
CPP
cat > "$task_dir/compare.f90" <<'FORTRAN'
program compare_gh_implementations
  use precision_mod, only: wp
  use gh_moments_mod, only: compute_gh_moments
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  implicit none
  real(wp), allocatable :: s(:), rho(:,:), omega(:,:), gamma(:,:)
  real(wp) :: re, mass, lo, hi, expected(13), actual(13), moments(3), spread(3), coefficients(7)
  real(wp) :: max_scaled, max_absolute, difference
  integer :: id, n, power, degree, reference_status, reference_nodes, nodes, status, ios, unit, i, cases
  character(len=1024) :: path
  call get_command_argument(1,path)
  open(newunit=unit,file=trim(path),status='old',action='read')
  max_scaled=0._wp; max_absolute=0._wp; cases=0
  do
    read(unit,*,iostat=ios) id,n,power,degree,reference_status,reference_nodes
    if (ios < 0) exit
    if (ios /= 0) error stop 'bad oracle header'
    read(unit,*) re,mass,lo,hi
    read(unit,*) expected
    allocate(s(n),rho(n,3),omega(n,3),gamma(n,3))
    do i=1,n
      read(unit,*) s(i),rho(i,:),omega(i,:),gamma(i,:)
    end do
    status=compute_gh_moments(s,rho,omega,gamma,power,re,mass,lo,hi,degree,moments,spread,coefficients,nodes)
    actual=[moments,spread,coefficients]
    if (status /= reference_status .or. nodes /= reference_nodes) then
      print *, 'status/node mismatch',id,status,reference_status,nodes,reference_nodes
      error stop 1
    end if
    if (status == 0) then
      difference=maxval(abs(actual-expected)/(1._wp+abs(expected)))
      max_scaled=max(max_scaled,difference)
      max_absolute=max(max_absolute,maxval(abs(actual-expected)))
      if (.not. (difference < 2.e-10_wp)) then
        print *, 'output mismatch',id,difference
        error stop 1
      end if
    else
      if (.not. all(ieee_is_nan(actual))) error stop 'failure retained output'
    end if
    cases=cases+1
    deallocate(s,rho,omega,gamma)
  end do
  close(unit)
  print '(A,I0)', 'PASS: identical C++/Fortran inputs; cases=',cases
  print '(A,ES24.16)', 'maximum absolute difference=',max_absolute
  print '(A,ES24.16)', 'maximum |difference|/(1+|reference|)=',max_scaled
  print *, 'All status codes and selected-node counts match exactly.'
end program compare_gh_implementations
FORTRAN
if [ "$(uname -s)" = Darwin ]; then
  export MACOSX_DEPLOYMENT_TARGET=26.4
fi
c++ -std=c++17 -O2 "$task_dir/oracle/oracle.cpp" "$task_dir/oracle/src/theory/gh_moments.cpp" -o "$task_dir/oracle/generate"
"$task_dir/oracle/generate" "$task_dir/cases.dat"
cmake -S "$task_dir/current" -B "$task_dir/current/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$task_dir/current/build" --target grass_ci_lib -j1
if [ "$(uname -s)" = Darwin ]; then
  gfortran -O2 -fcheck=all -I"$task_dir/current/build/ci_mod" "$task_dir/compare.f90" "$task_dir/current/build/libgrass_ci.a" -framework Accelerate $(pkg-config --libs fftw3) -o "$task_dir/compare"
else
  gfortran -O2 -fcheck=all -I"$task_dir/current/build/ci_mod" "$task_dir/compare.f90" "$task_dir/current/build/libgrass_ci.a" -llapack -lblas $(pkg-config --libs fftw3) -o "$task_dir/compare"
fi
"$task_dir/compare" "$task_dir/cases.dat"
