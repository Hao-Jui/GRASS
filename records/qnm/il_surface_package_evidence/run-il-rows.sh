#!/bin/bash
# IL arithmetic-reach rows once under the suite lock (CTest pulls the NeutralEOS and OutputDirs fixtures).
set -euo pipefail
cd "$(dirname "$0")/build"
ctest --output-on-failure -R '^(test_potential_qnm|test_potential_qnm_survey|test_potential_qnm_survey_rational|test_potential_qnm_rotating|test_qnm_sampled_roots|test_qnm_surface_moments)$' "$@"
