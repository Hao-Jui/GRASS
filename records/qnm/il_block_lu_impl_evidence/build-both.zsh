#!/bin/zsh
set -eu
root=$PWD
driver=$root/scratch/driver
logs=$root/scratch/logs
for kind in final base; do
  if [[ $kind = final ]]; then
    tree=$root
    targets=(test_qnm_tensor_grid test_qnm_block_sweep test_qnm_sampled_roots test_qnm_band_survey test_potential_qnm
      test_displacement_qnm test_m0_rotating_qnm test_dirac_qnm test_m0_rotating test_quasiradial_block
      test_nonradial_block test_gr_uniform neutral_polytrope_table)
  else
    tree=$root/scratch/base_src
    targets=(test_qnm_block_sweep test_potential_qnm test_dirac_qnm test_m0_rotating test_gr_uniform neutral_polytrope_table)
  fi
  zsh "$driver/locked.zsh" "$kind-build" 1.2 "$logs/$kind-build.log" zsh "$driver/build.zsh" "$tree" "${targets[@]}"
done
