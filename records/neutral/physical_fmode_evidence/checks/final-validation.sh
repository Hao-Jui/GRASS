#!/bin/bash
set -euo pipefail
cd /Users/horay/ptmp/GRASS
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cmake --build /private/tmp/grass-fmode-debug -j1 > /private/tmp/grass-fmode-debug-build-last.log 2>&1
ctest --test-dir /private/tmp/grass-fmode-debug -R 'test_neutral_|test_stationary_metric|test_eos|test_ad$|test_spectral|test_shoot_fix2_rp|test_gr_uniform' --output-on-failure
ctest --test-dir /private/tmp/grass-fmode-build -R '^physical_f_mode_' --output-on-failure
