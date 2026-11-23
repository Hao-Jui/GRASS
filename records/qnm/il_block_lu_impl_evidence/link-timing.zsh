#!/bin/zsh
set -eux
root=$1
tree=$2
out=$3
driver=$root/scratch/driver
build=$tree/build
mkdir -p "$out"
cd "$out"
awk '
  /^  subroutine solve_block_system\(/ {active=1}
  active && /logical :: estimate_condition, compute_residual/ {
    print "    integer, parameter :: clock_kind = selected_int_kind(18)"
    print "    integer(clock_kind) :: started, finished, tick_rate"
  }
  active && /^      call factor_block_(tridiagonal|banded)\(/ {
    print "      call system_clock(started, tick_rate)"
    print
    print "      call system_clock(finished)"
    print "      write(*,\047(A,ES22.14,I4)\047) \047LU_SECONDS \047, real(finished-started,wp)/real(tick_rate,wp),factor%info"
    timer=1
    next
  }
  /^  end subroutine solve_block_system/ {active=0}
  {print}
  END {if (!timer) exit 1}
' "$tree/src/perturbation/perturbation_grid_mod.f90" > perturbation_grid_mod.f90
flags=(-O3 -march=native -ffree-line-length-none -I"$build/ci_mod" -I"$driver" -J"$out")
fftw=/opt/homebrew/opt/fftw/lib
gfortran "${flags[@]}" -c perturbation_grid_mod.f90
for kind in potential displacement; do
  objects=()
  if [[ $kind == potential ]]; then
    input=$tree/tests/qnm/test_potential_qnm.f90
    objects=("$build/tests/CMakeFiles/test_utils.dir/unit/test_utils.f90.o")
  else
    input=$driver/displacement_survey.f90
  fi
  gfortran "${flags[@]}" -I"$build/mod" "$input" "${objects[@]}" perturbation_grid_mod.o "$build/libgrass_ci.a" \
    -framework Accelerate -L"$fftw" -Wl,-rpath,"$fftw" -lfftw3 -o "$kind"
done
