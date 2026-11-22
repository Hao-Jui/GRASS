#!/usr/bin/env bash
set -eu
executable=$1
parameters=$2
expected_failure=${3:-}
numeric_fields=$(cat "$(dirname "${BASH_SOURCE[0]}")/../numeric_fields.awk")
output=$(mktemp)
trap 'rm -f "$output"' EXIT
if "$executable" "$parameters" > "$output" 2>&1; then
  if [ -n "$expected_failure" ]; then
    cat "$output"
    echo 'FAIL: invalid physical candidate accepted'
    exit 1
  fi
else
  if [ -n "$expected_failure" ] && grep -Fq "$expected_failure" "$output"; then
    # Exactly one of the continuity and enrichment guards must fail.
    if ! awk -v expected="$expected_failure" "$numeric_fields"'
      function number(field,    value) { value = finite_number(field); if (value == "") bad = 1; return value + 0 }
      /^neutral: overlap, linear tolerance, conservation tolerance:/ { tolerance = number($NF) }
      /^neutral: lambda, null, metric, normalization, continuity, surface:/ {
        continuity = number($(NF-1)); have_residuals = 1
        if (nonfinite($0)) bad = 1
      }
      /^neutral: enrichment j_max/ {
        shift = number($(NF-1)); point_tolerance = number($NF); have_shift = 1
        if (nonfinite($0)) bad = 1
      }
      END {
        if (bad || !(have_residuals && have_shift && tolerance > 0 && point_tolerance > 0)) exit 1
        if (index(expected, "conservation")) exit !(continuity > tolerance && shift <= point_tolerance)
        exit !(continuity <= tolerance && shift > point_tolerance)
      }
    ' "$output"; then
      cat "$output"
      echo 'FAIL: refusal did not isolate the expected acceptance check'
      exit 1
    fi
    grep -E '^neutral: overlap, linear tolerance|^neutral: lambda, null|^neutral: enrichment' "$output"
    echo "PASS: refusal isolated to: $expected_failure"
    exit 0
  fi
  cat "$output"
  exit 1
fi
# Older equilibrium failure paths can STOP with exit status zero.
if ! grep -q '^PHYSICAL_STATUS 0 ' "$output" || ! grep -q '^PHYSICAL_RESULT ' "$output"; then
  cat "$output"
  echo 'FAIL: physical neutral solve did not complete'
  exit 1
fi
if ! awk "$numeric_fields"'
  /^PHYSICAL_(RESULT|LOCAL) |^EINSTEIN_DEFECT |^COEFFICIENTS |^neutral: (lambda|local Euler|refreshed|enrichment)/ {
    if (nonfinite($0)) bad = 1
  }
  END { exit bad }
' "$output"; then
  cat "$output"
  echo 'FAIL: physical neutral solve reported a non-finite result'
  exit 1
fi
grep -E '^PHYSICAL_RESULT |^neutral: lambda|^neutral: refreshed|^neutral: local Euler|^neutral: enrichment' "$output"
