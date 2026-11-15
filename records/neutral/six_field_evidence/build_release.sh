#!/bin/bash
# First build estimate <2 GiB for two compiler processes; single-thread BLAS.
set -eu
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
lock=/tmp/GRASS-build.lock.d
while ! mkdir "$lock" 2>/dev/null; do
  if [ -r "$lock/pid" ]; then
    owner=$(cat "$lock/pid")
    if ! kill -0 "$owner" 2>/dev/null; then
      rm "$lock/pid"
      rmdir "$lock"
      continue
    fi
  fi
  sleep 2
done
printf '%s\n' "$$" > "$lock/pid"
trap 'rm "$lock/pid"; rmdir "$lock"' EXIT
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DGRASS_PARAMETER_PANEL="$PWD/tests/CI/para_panel.f90"
cmake --build build -j 2
