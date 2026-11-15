#!/usr/bin/env bash
set -eu
executable=$1
parameters=$2
expected_failure=${3:-}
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
    if ! awk -v expected="$expected_failure" '
      /^neutral: overlap, linear tolerance, conservation tolerance:/ { tolerance = $NF + 0 }
      /^neutral: lambda, null, metric, normalization, continuity, surface:/ {
        continuity = $(NF-1) + 0; have_residuals = 1
      }
      /^neutral: enrichment/ { shift = $(NF-1) + 0; point_tolerance = $NF + 0; have_shift = 1 }
      END {
        if (!(have_residuals && have_shift && tolerance > 0 && point_tolerance > 0)) exit 1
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
grep -E '^PHYSICAL_RESULT |^neutral: lambda|^neutral: refreshed|^neutral: local Euler|^neutral: enrichment' "$output"
