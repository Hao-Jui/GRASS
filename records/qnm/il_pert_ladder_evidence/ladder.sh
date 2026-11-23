#!/bin/bash
set -euo pipefail
repo=$PWD
lane="$repo/build/il-pert-ladder"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 MKL_NUM_THREADS=1
export GFORTRAN_UNBUFFERED_ALL=yes
rg -n 'sacra_export = .false.' src/para_panel.f90 tests/CI/para_panel.f90
git diff --exit-code HEAD -- src tests
python3 "$lane/dispatch.py" "$@"
