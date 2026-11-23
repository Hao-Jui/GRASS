#!/bin/bash
set -eu

executable=$1
properties=$2
reference=$3
parameters=$4

rm -f -- "$properties"
"$executable" "$parameters"

awk '
  function magnitude(x) { return x < 0 ? -x : x }
  function matches(actual, expected,    a, e, i, number) {
    if (expected !~ / f =/) return actual == expected
    if (split(actual, a) != 18 || split(expected, e) != 18) return 0
    for (i = 1; i <= 18; i++) {
      if (i != 5 && i != 9 && i != 13 && i != 17 && a[i] != e[i]) return 0
    }
    number = "^[-+]?[0-9][.][0-9]+E[-+][0-9]+$"
    return a[5] ~ number && a[9] ~ number &&
      magnitude(a[5]-e[5]) <= 1e-4*magnitude(e[5]) &&
      magnitude(a[9]-e[9]) <= 1e-5 + 1e-3*magnitude(e[9]) &&
      shift_matches(a[13], e[13], number) && shift_matches(a[17], e[17], number)
  }
  function shift_matches(actual, expected, number) {
    if (expected == "unavailable") return actual == expected
    return actual ~ number && magnitude(actual-expected) <= 1.3e-9 + 1e-3*magnitude(expected)
  }
  NR == FNR { reference[++lines] = $0; next }
  /^ +Non-radial modes$/ { active = 1; blocks++ }
  /^ *$/ || /^ *\[Note: GH spread / { active = 0 }
  active {
    if (!matches($0, reference[++line])) {
      print "FAIL: expected " reference[line] "\n           got " $0
      failed = 1
    }
  }
  END {
    if (blocks != 1 || line != lines) {
      print "FAIL: expected one non-radial block with " lines " lines, got " blocks+0 " with " line+0 " lines"
      failed = 1
    }
    if (failed) exit 1
    print "non-radial block: PASS (" lines " lines)"
  }
' "$reference" "$properties"
