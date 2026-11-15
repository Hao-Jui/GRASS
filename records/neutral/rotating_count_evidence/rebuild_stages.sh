#!/bin/bash
# Rebuild the missing shared stages once; stop at the first failed exporter.
set -eu
test ! -e wolfram/stage/six_field_geometry.mx
for script in verify_six_field_euler derive_six_field_geometry \
  derive_six_field_e_tt derive_six_field_e_tr derive_six_field_e_tth \
  derive_six_field_e_tph derive_six_field_e_rr derive_six_field_e_rth \
  derive_six_field_e_rph derive_six_field_e_thth derive_six_field_e_thph \
  derive_six_field_e_phph verify_six_field_principal \
  verify_six_field_coupled_symbol verify_six_field_curvature_bianchi \
  verify_six_field_matter_bianchi verify_six_field_bianchi \
  derive_six_field_rw_reference verify_six_field_static_solution_count; do
  log="records/neutral/rotating_count_evidence/stage_${script}.log"
  printf 'STAGE script=%s estimate_GiB=2 wall_limit_s=600 cap_GiB=6\n' "$script"
  if ! bash records/neutral/rotating_count_evidence/run_wolfram.sh "$log" "wolfram/$script.wls"; then
    tail -15 "$log"
    exit 1
  fi
  if ! rg '=PASS' "$log"; then
    tail -15 "$log"
    exit 1
  fi
done
printf 'STAGE_REBUILD=PASS derive-once intermediates ready\n'
