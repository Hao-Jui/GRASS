#!/bin/bash
# Tail-only validation rows. Build in build-eos-tail before invoking a row.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
cd "$root"
part=${1:-suite}
case "$part" in suite|checks|compare|junction) ;; *) echo 'Expected suite, checks, compare, or junction'; exit 2 ;; esac
lock=/tmp/GRASS-suite.lock.d
if ! mkdir "$lock" 2>/dev/null; then
  owner=$(cat "$lock/pid" 2>/dev/null || true)
  if [[ ! $owner =~ ^[0-9]+$ ]] || kill -0 "$owner" 2>/dev/null; then
    echo "Suite lock unavailable (owner $owner)"; exit 75
  fi
  rm -f "$lock/pid"
  rmdir "$lock"
  mkdir "$lock"
fi
echo $$ > "$lock/pid"
trap 'rm -f eos/test_tail_refusal.dat "$lock/pid"; rmdir "$lock"' EXIT
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRASS_TIMING=0
unset GRASS_E_CENTER
out=build-eos-tail/step2/post
mkdir -p "$out" Cont Res
if [[ $part == suite ]]; then
  /usr/bin/time -l ctest --test-dir build-eos-tail --output-on-failure -j 1 > "$out/ctest.log" 2>&1
  cp build-eos-tail/Testing/Temporary/LastTest.log "$out/LastTest.log"
  rg 'tests passed|tests failed|Total Test time' "$out/ctest.log"
fi
if [[ $part == checks ]]; then
  for row in gamma gamma-high a pt; do
    if build-eos-tail/tests/test_eos "refuse-$row" > "$out/refuse-$row.log" 2>&1; then
      echo "Missing refusal: $row"; exit 1
    fi
    case "$row" in
      gamma) expected='tail Gamma must be > 1' ;;
      gamma-high) expected='tail Gamma > 2 has divergent surface density responses' ;;
      a) expected='tail a must be > 0' ;;
      pt) expected='tail first rows lie in a detected phase transition' ;;
    esac
    rg -F "ERROR STOP loadEos: $expected" "$out/refuse-$row.log"
  done
fi
if [[ $part == compare ]]; then
  pre=build-eos-tail/step2/pre
  rm -f Cont/properties.dat
  GRASS_E_CENTER=0.8e15 /usr/bin/time -l build-eos-tail/tests/test_gr_uniform > "$out/gr.log" 2>&1
  cp Cont/properties.dat "$out/gr_uniform.properties"
  cmp "$pre/gr_uniform.properties" "$out/gr_uniform.properties"
  /usr/bin/time -l build-eos-tail/tests/test_tov_love > "$out/tov.log" 2>&1
  rg '^compactness, k2:' "$out/tov.log" > "$out/tov_love.full_precision"
  cmp "$pre/tov_love.full_precision" "$out/tov_love.full_precision"
  rm -f Cont/properties.dat
  /usr/bin/time -l build-eos-tail/tests/physical_f_mode_driver tests/neutral/relativistic.nml > "$out/n1.log" 2>&1
  cp Cont/properties.dat "$out/n1_equilibrium.properties"
  cmp "$pre/n1_equilibrium.properties" "$out/n1_equilibrium.properties"
  shasum -a 256 "$out/gr_uniform.properties" "$out/tov_love.full_precision" "$out/n1_equilibrium.properties"
  echo 'BITWISE scaffolding removal: 3/3 named outputs identical'
fi
if [[ $part == junction ]]; then
  /usr/bin/time -l build-eos-tail/tests/test_tov_love > "$out/tov-no-junction.log" 2>&1
  rg '^compactness, k2:' "$out/tov-no-junction.log" > "$out/tov_no_junction.full_precision"
  cmp "$out/tov_love.full_precision" "$out/tov_no_junction.full_precision"
  echo 'BITWISE junction removal: TOV compactness/k2 identical'
fi
