#!/bin/bash
set -euo pipefail
repo=$PWD
lane="$repo/build/il-pert-ladder"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export GFORTRAN_UNBUFFERED_ALL=yes
cd "$lane/run"
python3 "$lane/watch.py" configure 0.3 cmake -S "$repo" -B "$lane/release" -DCMAKE_BUILD_TYPE=Release \
  > "$lane/configure.log" 2>&1
python3 "$lane/watch.py" build 1.2 cmake --build "$lane/release" --target test_potential_qnm -j 2 \
  > "$lane/build.log" 2>&1
python3 "$lane/watch.py" own-201 0.85 "$lane/release/tests/test_potential_qnm" \
  "$repo/tests/qnm/potential_qnm_rotating.nml" rotating_ci > "$lane/own-201.log" 2>&1
