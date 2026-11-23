#!/bin/zsh
set -eu
root=$PWD
driver=$root/scratch/driver
log=$root/scratch/logs
if [[ ${1:-} != surveys ]]; then
zsh "$driver/run-pencils.zsh"
zsh "$driver/locked.zsh" compare-pencils 0.2 "$log/compare-pencils.log" \
  node "$driver/compare.mjs" pencil "$root/scratch/run-base" "$root/scratch/run-final"
zsh "$driver/locked.zsh" compare-dirac 0.2 "$log/compare-dirac.log" \
  node "$driver/compare.mjs" dirac "$log/base-dirac-capture.log" "$log/final-dirac-capture.log"
fi
zsh "$driver/run-surveys.zsh"
for build in final base; do
  result=0
  zsh "$driver/ctest-one.zsh" "$build" || result=$?
  print -r -- "$build CTest exit $result"
  if [[ $result -eq 75 ]]; then exit 75; fi
done
for sentinel in gr_uniform.properties m0_rotating.rows; do
  cmp "$log/base-$sentinel" "$log/final-$sentinel"
  wc -c "$log/base-$sentinel"
  shasum -a 256 "$log/base-$sentinel" "$log/final-$sentinel"
done
