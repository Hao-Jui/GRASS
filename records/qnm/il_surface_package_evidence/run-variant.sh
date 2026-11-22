#!/bin/bash
# Usage: run-variant.sh <binary> <label> <parts> [grids]: spherical IL f-mode roots, frozen 1601 donor, S3 seeds.
set -euo pipefail
cd "$(dirname "$0")"
binary=$1; label=$2; parts=$3; grids=${4:-"201 401 801"}
for row in 'ilmpa 1.4847495913258923 0.00079467659116198028' 'ilsly 1.8422832409122509 0.00094680730555309241' \
  'ilsphere 1.66144677 0.0008193416'; do
  read -r model re im <<< "$row"
  for p in $grids; do
    PARTS=$parts bash run-case.sh "$binary" "$label-$model-$p" "$model" root J 1601 "$p" -1. "$re" "$im" || \
      echo "FAILED $label-$model-$p"
  done
done
