#!/bin/zsh
set -eu
root=$PWD
kind=$1
logs=$root/scratch/logs
sentinels='^(test_gr_uniform|test_m0_rotating|test_qnm_block_sweep)$'
reach='^(test_potential_qnm(_survey|_survey_rational|_rotating)?|test_qnm_sampled_roots|test_qnm_band_survey|test_displacement_survey_loewner|test_displacement_qnm|test_m0_rotating_qnm|test_dirac_qnm(_loose|_unstable|_spectrum)?|test_quasiradial_block(_rotating)?|test_nonradial_block(_rotating|_off)?|test_gr_uniform|test_m0_rotating|test_qnm_tensor_grid|test_qnm_block_sweep)$'
tree=$root
selected=$reach
if [[ $kind == base ]]; then
  tree=$root/scratch/base_src
  selected=$sentinels
fi
run=$root/scratch/run-$kind
ctest_dir=$run/ctest
mkdir -p "$ctest_dir/tests"
cp "$tree/build/CTestTestfile.cmake" "$ctest_dir/CTestTestfile.cmake"
sed -e "s|WORKING_DIRECTORY \"$tree\"|WORKING_DIRECTORY \"$run\"|g" \
    -e "s|\"$tree/Cont/|\"$run/Cont/|g" \
    -e "s|\"$tree/Cont\"|\"$run/Cont\"|g" \
    -e "s|\"$tree/Res\"|\"$run/Res\"|g" \
    -e "s|\"$tree/tests/run_regression.sh\"|\"$root/scratch/driver/capture_properties.sh\" \"$tree/tests/run_regression.sh\"|g" \
    -e "s|\"$tree/tests/qnm/check_nonradial_block.sh\"|\"$root/scratch/driver/capture_properties.sh\" \"$tree/tests/qnm/check_nonradial_block.sh\"|g" \
    "$tree/build/tests/CTestTestfile.cmake" > "$ctest_dir/tests/CTestTestfile.cmake"
result=0
/bin/zsh "$root/scratch/driver/locked.zsh" "$kind-ctest" 2.8 "$logs/$kind-ctest.log" \
  ctest --test-dir "$ctest_dir" -j 1 -V -FA '^NeutralEOS$' -R "$selected" || result=$?
if [[ $result -eq 75 ]]; then exit 75; fi
cp "$ctest_dir/test_gr_uniform.properties" "$logs/$kind-gr_uniform.properties"
awk '/: ROTATING_/ { sub(/^[[:space:]]*[0-9]+: /, ""); sub(/[[:blank:]]+cpu s[[:blank:]]+[0-9.]+[[:blank:]]*$/, ""); print; rows++ }
     END {exit rows==0}' "$logs/$kind-ctest.log" > "$logs/$kind-m0_rotating.rows"
exit "$result"
