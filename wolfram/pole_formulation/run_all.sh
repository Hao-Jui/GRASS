#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout)
[[ -x "$watchdog" ]]
lock=/tmp/GRASS-suite.lock.d
while ! mkdir "$lock" 2>/dev/null; do
  if [[ -s "$lock/pid" ]]; then
    read -r owner < "$lock/pid" || owner=
    if [[ "$owner" =~ ^[1-9][0-9]*$ ]] && ! reason=$(LC_ALL=C kill -0 "$owner" 2>&1) \
      && [[ "$reason" == *"No such process"* ]] && mkdir "$lock/reap" 2>/dev/null; then
      read -r current < "$lock/pid" || current=
      if [[ "$current" == "$owner" ]] && ! reason=$(LC_ALL=C kill -0 "$owner" 2>&1) \
        && [[ "$reason" == *"No such process"* ]]; then
        rm "$lock/pid"
        rmdir "$lock/reap"
        rmdir "$lock"
        continue
      fi
      rmdir "$lock/reap"
    fi
  fi
  sleep 2
done
trap 'rm -f "$lock/pid"; rmdir "$lock"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
printf '%s\n' "$$" > "$lock/pid"
sysctl vm.swapusage || vm_stat
find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
# Estimated RSS 0.5 GiB for the exact small systems. Enforce a 2 GiB cap.
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
status=0
/usr/bin/time -l "$timeout_cmd" -k 4s 116s "$watchdog" -m 2 "$here/constraint_and_traction.wl" || status=$?
if remaining=$(pgrep -x WolframKernel); then
  printf 'WolframKernel processes at exit: %s\n' "$remaining" >&2
fi
exit "$status"
