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
    echo 'PASS: projected null rejected by physical conservation check'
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
