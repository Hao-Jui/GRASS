#!/bin/zsh
set -eu
root=$PWD
driver=$root/scratch/driver
log=$root/scratch/logs
zsh "$driver/locked.zsh" replay-build 0.4 "$log/replay-build.log" zsh "$driver/link-replay.zsh" "$root"
for k in 1 2 3; do
  zsh "$driver/locked.zsh" "G1-sphere-$k" 3.4 "$log/sphere-$k-replay.log" \
    "$driver/replay/replay" "$root/scratch/run-base/sphere-$k.operator"
done
