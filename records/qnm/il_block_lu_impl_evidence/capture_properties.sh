#!/bin/bash
set -u
script=$1
shift
status=0
bash "$script" "$@" || status=$?
if [ -f "$2" ]; then
  name=$(basename "$3" .ref)
  cp "$2" "ctest/$name.properties" || exit 2
fi
exit "$status"
