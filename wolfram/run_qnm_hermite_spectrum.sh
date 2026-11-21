#!/bin/bash
set -eu
script_dir=$(cd "$(dirname "$0")" && pwd)
lock=/tmp/GRASS-suite.lock.d
until mkdir "$lock" 2>/dev/null; do sleep 3; done
trap 'rm -f "$lock/pid"; rmdir "$lock"' EXIT
printf '%s\n' "$$" > "$lock/pid"
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 \
  "$script_dir/verify_qnm_hermite_spectrum.wls"
