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
    if (split(actual, a) != 9 || split(expected, e) != 9) return 0
    for (i = 1; i <= 9; i++) {
      if (i != 4 && i != 8 && a[i] != e[i]) return 0
    }
    number = "^[-+]?[0-9][.][0-9]+E[-+][0-9]+$"
    return a[4] ~ number && a[8] ~ number &&
      magnitude(a[4]-e[4]) <= 1e-4*magnitude(e[4]) &&
      magnitude(a[8]-e[8]) <= 1e-5 + 1e-3*magnitude(e[8])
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
