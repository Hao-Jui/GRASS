#!/bin/bash
# Usage: link-variant.sh <tree> <build> <binary>: the scratch split driver against a given tree and build.
set -euo pipefail
cd "$(dirname "$0")"
flags=(-ffree-line-length-none -O3 -march=native)
mkdir -p mod-$3
perl hook.pl "$1/src/perturbation/perturbation_grid_mod.f90" > mod-$3/perturbation_grid_mod.f90
/opt/homebrew/bin/gfortran "${flags[@]}" -I $2/ci_mod -J mod-$3 -c mod-$3/perturbation_grid_mod.f90 -o mod-$3/perturbation_grid_mod.o
/opt/homebrew/bin/gfortran "${flags[@]}" -I mod-$3 -I $2/ci_mod split_driver.f90 mod-$3/perturbation_grid_mod.o independent.o \
  $2/libgrass_ci.a -L/opt/homebrew/opt/fftw/lib -lfftw3 -framework Accelerate -lstdc++ -o $3
