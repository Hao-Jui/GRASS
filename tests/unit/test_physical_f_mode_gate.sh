#!/bin/bash
# Feeds tests/neutral/test_physical_f_mode.sh canned driver output, so the gate itself is tested in milliseconds.
set -u

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
driver=$(mktemp "${TMPDIR:-/tmp}"/grass-physical-driver.XXXXXX) || exit 1
input=$(mktemp "${TMPDIR:-/tmp}"/grass-physical-output.XXXXXX) || exit 1
trap 'rm -f "$driver" "$input"' EXIT

# The stand-in prints its argument file; the first line of that file is its exit status.
printf '#!/bin/bash\ntail -n +2 "$1"\nexit "$(head -n 1 "$1")"\n' > "$driver"
chmod +x "$driver"

passed=0
failed=0

completed() { # result, local Euler, Einstein defect
  printf '0\n'
  printf 'PHYSICAL_STATUS 0 ok\n'
  printf 'PHYSICAL_RESULT    3.1E-01   8.0E-01   2.8E-01   %s   7.9E-07   1.9E-10   2.6E-14   1.9E-02   5.1E-03\n' "$1"
  printf 'PHYSICAL_LOCAL normalization, Euler:    6.8E-16   %s\n' "$2"
  printf 'EINSTEIN_DEFECT    1.0E-03   %s\n' "$3"
}

refused() { # continuity, shift
  printf '1\n'
  printf 'neutral: overlap, linear tolerance, conservation tolerance:    7.0E-01   1.0E-08   9.3E-03\n'
  printf 'neutral: enrichment tolerance (relative neutral axis-ratio shift):    1.00000E-03\n'
  printf 'neutral: lambda, null, metric, normalization, continuity, surface:   2.6E-07   1.9E-10   2.6E-14   6.8E-16   %s   5.1E-03\n' "$1"
  printf 'neutral: enrichment j_max, k_max, overlap, R, R_enriched, d r_ratio/dR, axis shift, tolerance:   4  2   9.9E-01   2.6E-07   8.4E-04  -1.0E-02   %s   1.0E-03\n' "$2"
  printf '%s\n' "$expected"
}

expect_status() { # status, name, [expected refusal]
  wanted=$1
  name=$2
  shift 2
  if bash "$root/tests/neutral/test_physical_f_mode.sh" "$driver" "$input" "$@" >/dev/null 2>&1; then
    actual=0
  else
    actual=1
  fi
  if [ "$actual" -eq "$wanted" ]; then
    passed=$((passed + 1))
  else
    echo "FAIL: $name expected status $wanted, got $actual"
    failed=$((failed + 1))
  fi
}

completed 4.6E-02 1.0E-14 2.0E-03 > "$input"
expect_status 0 "finite completed run is accepted"
completed NaN 1.0E-14 2.0E-03 > "$input"
expect_status 1 "NaN result is refused"
completed 4.6E-02 Infinity 2.0E-03 > "$input"
expect_status 1 "infinite local residual is refused"
completed 4.6E-02 1.0E-14 NaN > "$input"
expect_status 1 "NaN Einstein defect is refused"

expected='neutral: null candidate fails physical conservation'
refused 1.9E-02 1.1E-05 > "$input"
expect_status 0 "isolated continuity refusal is accepted" "$expected"
refused NaN 1.1E-05 > "$input"
expect_status 1 "NaN continuity is refused" "$expected"
refused Infinity 1.1E-05 > "$input"
expect_status 1 "infinite continuity is refused" "$expected"
refused 1.9E-02 NaN > "$input"
expect_status 1 "NaN enrichment shift is refused" "$expected"
refused 1.234560-150 1.1E-05 > "$input"
expect_status 1 "three-digit exponent below the tolerance does not count as above it" "$expected"

expected='neutral: trial enrichment shifts the neutral axis ratio'
refused 1.9E-03 5.0E-02 > "$input"
expect_status 0 "isolated enrichment refusal is accepted" "$expected"
refused NaN 5.0E-02 > "$input"
expect_status 1 "NaN continuity does not count as within its tolerance" "$expected"

echo "physical_f_mode_gate: $passed passed, $failed failed"
test "$failed" -eq 0
