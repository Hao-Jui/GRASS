#!/bin/zsh
set -eu
root=$PWD
driver=$root/scratch/driver
log=$root/scratch/logs
for kind in base final; do
  tree=$root
  if [[ $kind == base ]]; then tree=$root/scratch/base_src; fi
  zsh "$driver/locked.zsh" "$kind-timing-build" 0.6 "$log/$kind-timing-build.log" \
    zsh "$driver/link-timing.zsh" "$root" "$tree" "$driver/$kind/timing"
done
inputs=$root/records/qnm/il_math_study_evidence
for model estimate in n1 1.6 mpa1 2.6 sly 1.6 disp 2.8; do
  for kind in base final; do
    cd "$root/scratch/run-$kind"
    binary=$driver/$kind/timing
    case $model in
      n1) args=("$binary/potential" "$inputs/n1_sphere.nml" survey) ;;
      mpa1) args=("$binary/potential" "$driver/mpa1_axis088.nml" survey) ;;
      sly) args=("$binary/potential" "$driver/sly_sphere.nml" survey) ;;
      disp) args=("$binary/displacement" "$driver/disp_axis080.nml") ;;
    esac
    zsh "$driver/locked.zsh" "$kind-$model-survey" "$estimate" "$log/$kind-$model-survey.log" "${args[@]}"
  done
  zsh "$driver/locked.zsh" "compare-$model-survey" 0.2 "$log/compare-$model-survey.log" \
    node "$driver/compare.mjs" survey "$model" "$log"
done
