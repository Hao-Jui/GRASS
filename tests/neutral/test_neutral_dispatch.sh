#!/usr/bin/env bash
set -eu
executable=$1
work=$(mktemp -d)
output=$work/output
trap 'rm -rf "$work"' EXIT
for choice in 2d rp; do
  "$executable" "$choice" > "$output" 2>&1
done
for choice in m0 rotation hc derivative; do
  if "$executable" "$choice" > "$output" 2>&1; then
    cat "$output"
    echo "FAIL: neutral refusal returned success: $choice"
    exit 1
  fi
  case "$choice" in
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
for choice in valid wrong_m wrong_eos zero_coefficients nonfinite_coefficients; do
  m=2
  eos=MPA1
  coefficients='1 0 0 0 0 0 0 0'
  case "$choice" in
    wrong_m) m=3 ;;
    wrong_eos) eos=other ;;
    zero_coefficients) coefficients='0 0 0 0 0 0 0 0' ;;
    nonfinite_coefficients) coefficients='NaN 0 0 0 0 0 0 0' ;;
  esac
  cat > "$work/reference" <<EOF
# EOS: $eos
# m, n_s, n_mu, j_max, k_max: $m 201 8 3 1
# trial coefficients: $coefficients
# r mu log_enthalpy delta_U
EOF
  if "$executable" reference "$work/reference" > "$output" 2>&1; then
    if [ "$choice" != valid ]; then
      echo "FAIL: incompatible reference accepted: $choice"
      exit 1
    fi
  else
    if [ "$choice" = valid ] || ! grep -Fq 'neutral: incompatible or malformed continuation reference' "$output"; then
      cat "$output"
      echo "FAIL: incorrect continuation reference handling: $choice"
      exit 1
    fi
  fi
done
echo 'test_neutral_dispatch: 3 supported requests and 8 refusal paths passed'
