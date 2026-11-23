#!/bin/zsh
set -eu
root=$PWD
driver=$root/scratch/driver
log=$root/scratch/logs
cases=(mpa1 displacement dirac rapid10 rapid12)
count=(5 3 1 2 2)
capture_estimate=(3.0 3.6 1.3 4.4 6.3)
reference_estimate=(3.4 3.5 1.0 4.8 6.8)
zsh "$driver/locked.zsh" capture-build 0.4 "$log/capture-dirac-build.log" \
  zsh "$driver/link-capture.zsh" "$driver" "$root/scratch/base_src/build" "$driver/base" -DBASE_LAYOUT
cd "$root/scratch/run-base"
for c in {1..5}; do
  case_name=$cases[$c]
  zsh "$driver/locked.zsh" "base-$case_name-capture" "$capture_estimate[$c]" "$log/base-$case_name-capture.log" \
    "$driver/base/capture" "$case_name" "$case_name-"
  extra=()
  if [[ $case_name == rapid* ]]; then extra=(no-pivot); fi
  for k in {1..5}; do
    (( k <= count[$c] )) || break
    zsh "$driver/locked.zsh" "G1-$case_name-$k" "$reference_estimate[$c]" "$log/$case_name-$k-replay.log" \
      "$driver/replay/replay" "$case_name-$k.operator" "${extra[@]}"
    if awk '/^SET / && $(NF-1) == "F" {fail=1} END {exit !fail}' "$log/$case_name-$k-replay.log"; then
      exit 81
    fi
  done
done
