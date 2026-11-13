#!/usr/bin/env bash
set -eu
executable=$1
output=$(mktemp)
trap 'rm -f "$output"' EXIT
for choice in 2d rp m0 rotation hc derivative; do
  if "$executable" "$choice" > "$output" 2>&1; then
    cat "$output"
    echo "FAIL: neutral refusal returned success: $choice"
    exit 1
  fi
  case "$choice" in
    2d|rp) expected='neutral: Einstein-fluid metric BVP is not implemented' ;;
    m0) expected='neutral: m=0 implementation is deferred' ;;
    rotation|hc) expected='neutral: requires GR, uniform NS, m=2..5 and SHOOT_2D or SHOOT_FIX2_RP' ;;
    derivative) expected='deriv_m_field: MDIV must be at least 2' ;;
  esac
  if ! grep -Fq -- "$expected" "$output"; then
    cat "$output"
    echo "FAIL: incorrect neutral refusal: $choice"
    exit 1
  fi
done
echo 'test_neutral_dispatch: 6 refusal paths passed'
