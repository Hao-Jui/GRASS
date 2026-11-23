#!/bin/zsh
set -eu
root=$PWD
driver=$root/scratch/driver
log=$root/scratch/logs
zsh "$driver/locked.zsh" final-capture-build 0.4 "$log/final-capture-dirac-build.log" \
  zsh "$driver/link-capture.zsh" "$driver" "$root/build" "$driver/final"
cd "$root/scratch/run-final"
for case_name estimate in sphere 3.0 mpa1 3.0 displacement 3.6 dirac 1.3; do
  zsh "$driver/locked.zsh" "final-$case_name-capture" "$estimate" "$log/final-$case_name-capture.log" \
    "$driver/final/capture" "$case_name" "$case_name-"
done
