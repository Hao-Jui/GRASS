#!/bin/zsh
set -eu
repo=$PWD
driver=$repo/scratch/driver
log=$repo/scratch/logs
zsh "$driver/locked.zsh" capture-build 0.4 "$log/capture-build.log" \
  zsh "$driver/link-capture.zsh" "$driver" "$repo/scratch/base_src/build" "$driver/base" -DBASE_LAYOUT
zsh "$driver/locked.zsh" final-capture-build 0.4 "$log/final-capture-build.log" \
  zsh "$driver/link-capture.zsh" "$driver" "$repo/build" "$driver/final"
cd "$repo/scratch/run-base"
zsh "$driver/locked.zsh" base-sphere-capture 3.0 "$log/base-sphere-capture.log" \
  "$driver/base/capture" sphere sphere-
