#!/usr/bin/env bash
set -eu
executable=$1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "${2:?working directory with the generated EOS fixtures is required}"
work=./Res
output=$work/output
for choice in 2d rp m0-trials; do
  "$executable" "$choice" > "$output" 2>&1
done
for choice in rotation derivative shoot-stall shoot-nonfinite no-omega neutral-j-fix2 neutral-j-1d; do
  if "$executable" "$choice" > "$output" 2>&1; then
    cat "$output"
    echo "FAIL: refusal returned success: $choice"
    exit 1
  else
    status=$?
  fi
  case "$choice" in
    rotation) expected='neutral: requires GR, uniform NS, m=0 or 2..5 and SHOOT_2D' ;;
    derivative) expected='deriv_m_field: MDIV must be at least 2' ;;
    shoot-stall) expected='no converged model' ;;
    shoot-nonfinite) expected='evaluate_solution: non-finite residual' ;;
    no-omega) expected="Omega can't be found" ;;
    neutral-j-fix2) expected='neutral: FIX1 = "neutral" requires FIX2 = "J_goal"' ;;
    neutral-j-1d) expected='neutral: FIX1 = "neutral" requires SHOOT_2D' ;;
  esac
  if ! grep -Fq -- "$expected" "$output"; then
    cat "$output"
    echo "FAIL: incorrect refusal: $choice"
    exit 1
  fi
  case "$choice" in
    neutral-j-*) printf '%s (exit %s)\n' "$expected" "$status" ;;
  esac
done
zero_tail='0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0'
for choice in valid wrong_m wrong_eos zero_coefficients nonfinite_coefficients untagged m0_basis; do
  m=2
  eos=MPA1
  coefficients="1 $zero_tail"
  tag='# trial basis: m>=2 shifted Jacobi v1'
  expected='neutral: incompatible or malformed continuation reference'
  case "$choice" in
    wrong_m) m=3 ;;
    wrong_eos) eos=other ;;
    zero_coefficients) coefficients="0 $zero_tail" ;;
    nonfinite_coefficients) coefficients="NaN $zero_tail" ;;
    untagged) tag=''; expected='m>=2 continuation now requires shifted Jacobi coefficients' ;;
    m0_basis) tag='# trial basis: m=0 shifted Jacobi v1'; expected='m>=2 continuation now requires shifted Jacobi coefficients' ;;
  esac
  cat > "$work/reference" <<EOF
# EOS: $eos
# m, n_s, n_mu, j_max, k_max: $m 201 8 5 2
$tag
# trial coefficients: $coefficients
# r mu log_enthalpy delta_U
EOF
  if "$executable" reference "$work/reference" > "$output" 2>&1; then
    if [ "$choice" != valid ]; then
      echo "FAIL: incompatible reference accepted: $choice"
      exit 1
    fi
  else
    if [ "$choice" = valid ] || ! grep -Fq "$expected" "$output"; then
      cat "$output"
      echo "FAIL: incorrect continuation reference handling: $choice"
      exit 1
    fi
  fi
done
for choice in tagged untagged unknown_basis; do
  tag='# trial basis: m=0 shifted Jacobi v1'
  case "$choice" in
    untagged) tag='' ;;
    unknown_basis) tag='# trial basis: m=0 monomial' ;;
  esac
  cat > "$work/reference" <<EOF
# EOS: MPA1
# m, n_s, n_mu, j_max, k_max: 0 201 8 0 0
$tag
# trial coefficients: 1
# r mu
EOF
  if "$executable" reference-m0 "$work/reference" > "$output" 2>&1; then
    if [ "$choice" != tagged ]; then
      echo "FAIL: incompatible m=0 reference basis accepted: $choice"
      exit 1
    fi
  elif [ "$choice" = tagged ] || ! grep -Fq 'm=0 continuation now requires shifted Jacobi coefficients' "$output"; then
    cat "$output"
    echo "FAIL: incorrect m=0 reference basis handling: $choice"
    exit 1
  fi
done
for choice in hc-baseline hc; do
  "$executable" "$choice" > "$output" 2>&1
  if ! grep -Fq 'test_neutral_dispatch: background shooting completed' "$output" || grep -Fq 'neutral:' "$output"; then
    cat "$output"
    echo "FAIL: inactive neutral selection affected 1D shooting: $choice"
    exit 1
  fi
  if [ "$choice" = hc-baseline ]; then
    cp Cont/properties.dat "$work/baseline-properties"
  elif ! cmp -s Cont/properties.dat "$work/baseline-properties"; then
    diff -u "$work/baseline-properties" Cont/properties.dat || true
    echo 'FAIL: inactive neutral selection changed the background solution'
    exit 1
  fi
done
if ! "$executable" shoot-from-sphere > "$output" 2>&1 ||
  ! grep -Fq 'test_neutral_dispatch: background shooting completed' "$output"; then
  cat "$output"
  echo 'FAIL: shooting from the sphere did not reach a near-spherical model'
  exit 1
fi
test ! -e Cont/neutral_mode.dat
echo 'test_neutral_dispatch: 1D outputs identical; 2D checks, near-sphere shooting and refusals passed'
certificate=$work/neutral_j_mode.dat
rm -f -- "$certificate"
started=$SECONDS
if ! "$executable" neutral-j > "$output" 2>&1 || ! test -s "$certificate"; then
  cat "$output"
  echo 'FAIL: fixed-J shoot did not certify a neutral model'
  exit 1
fi
echo "test_neutral_dispatch: fixed-J shoot certified in $((SECONDS-started)) s"
