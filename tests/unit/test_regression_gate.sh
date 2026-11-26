#!/bin/bash
set -u

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
props=$(mktemp "${TMPDIR:-/tmp}"/grass-regression-props.XXXXXX) || exit 1
ref=$(mktemp "${TMPDIR:-/tmp}"/grass-regression-ref.XXXXXX) || exit 1
trap 'rm -f "$props" "$ref"' EXIT

passed=0
failed=0

expect_status() {
  expected=$1
  name=$2
  if bash "$root/tests/check_regression.sh" "$props" "$ref" >/dev/null 2>&1; then
    actual=0
  else
    actual=1
  fi
  if [ "$actual" -eq "$expected" ]; then
    passed=$((passed + 1))
  else
    echo "FAIL: $name expected status $expected, got $actual"
    failed=$((failed + 1))
  fi
}

printf 'M4/M^5 = -1.00015\n' > "$props"
printf 'M4/M^5 = -1.0 tol=2e-4\n' > "$ref"
expect_status 0 "field override accepts value inside boundary"

printf 'M4/M^5 = -1.00021\n' > "$props"
expect_status 1 "field override rejects value outside boundary"

printf 'ADM Mass = 1.00015\n' > "$props"
printf 'ADM Mass = 1.0\n' > "$ref"
expect_status 1 "default tolerance remains strict"

printf 'M4/M^5 = -1.0\n' > "$props"
printf 'M4/M^5 = -1.0 tol=0\n' > "$ref"
expect_status 1 "non-positive override is refused"

printf 'M4/M^5 = -1.0 tol=1e999\n' > "$ref"
expect_status 1 "infinite override is refused"

printf 'Baryonic Mass = 2.1 M_o ( binding =  -2.2E-01 )\n' > "$ref"
printf 'Baryonic Mass = 2.1 M_o ( binding =  -2.2E-01 )\n' > "$props"
expect_status 0 "line with a second field is accepted"

printf 'Baryonic Mass = 2.1 M_o ( binding =        NaN )\n' > "$props"
expect_status 1 "NaN in a later field is refused"

printf 'Baryonic Mass = 2.1 M_o ( binding =  -Infinity )\n' > "$props"
expect_status 1 "infinity in a later field is refused"

printf 'Baryonic Mass = 2.1 M_o ( binding = ********** )\n' > "$props"
expect_status 1 "overflowed later field is refused"

printf 'Central energy = 3.0 g/cm^3\n' > "$ref"
printf 'Central energy =                NaN    g/cm^3\n' > "$props"
expect_status 1 "NaN is not replaced by a digit of its unit"

printf 'Central rho = 5.0E-04\n' > "$ref"
printf 'Central rho =        NaN  5.0E-04\n' > "$props"
expect_status 1 "NaN is not replaced by a later field"

printf 'GH M4/M^5 = 1.0\n' > "$ref"
printf 'GH M4/M^5 =   1.000000000+150\n' > "$props"
expect_status 1 "three-digit exponent is not dropped"

printf 'GH M4/M^5 = 1.0e150\n' > "$ref"
expect_status 0 "three-digit positive exponent is read"

printf 'GH M4/M^5 = 1.0e-150\n' > "$ref"
printf 'GH M4/M^5 =   1.000000000-150\n' > "$props"
expect_status 0 "three-digit negative exponent is read"

printf 'GH M4/M^5 = 1e999\n' > "$ref"
printf 'GH M4/M^5 = 1e999\n' > "$props"
expect_status 1 "number outside double precision is refused"

printf 'ADM Mass = NaN ( chi = 0.4 )\n' > "$ref"
printf 'ADM Mass = 0.4 ( chi = 0.4 )\n' > "$props"
expect_status 1 "NaN reference is refused"

echo "regression_gate: $passed passed, $failed failed"
test "$failed" -eq 0
