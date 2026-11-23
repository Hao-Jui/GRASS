#!/bin/bash
set -euo pipefail
repo=$PWD
lane="$repo/build/il-pert-ladder"
release="$lane/release"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$lane/run"
python3 "$lane/watch.py" link-driver 0.5 gfortran -O3 -march=native -ffree-line-length-none \
  -I"$release/ci_mod" -I"$release/mod" "$lane/driver.f90" \
  "$release/tests/CMakeFiles/test_utils.dir/unit/test_utils.f90.o" "$release/libgrass_ci.a" \
  -framework Accelerate -L"$(pkg-config --variable=libdir fftw3)" -lfftw3 \
  -o "$lane/potential" > "$lane/link-driver.log" 2>&1
