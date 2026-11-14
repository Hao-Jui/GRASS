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
    if ! awk '
      /^neutral: overlap, linear tolerance, conservation tolerance:/ { tolerance = $NF + 0 }
      /^neutral: lambda, null, metric, normalization, continuity, surface:/ {
        continuity = $(NF-1) + 0; surface = $NF + 0; have_residuals = 1
      }
      END { exit !(have_residuals && tolerance > 0 && continuity < tolerance && surface > tolerance) }
    ' "$output"; then
      cat "$output"
      echo 'FAIL: refusal did not isolate the surface conservation check'
      exit 1
    fi
    grep -E '^neutral: overlap, linear tolerance|^neutral: lambda, null' "$output"
    echo 'PASS: continuity accepted and projected null rejected by surface conservation check'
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
grep -E '^PHYSICAL_RESULT |^neutral: lambda|^neutral: refreshed|^neutral: local Euler' "$output"
