#!/bin/bash
# Run from the worktree. Usage: script scratch-path command [...]
set -euo pipefail
scratch=$1
shift
mkdir -p "$scratch"
scratch=$(cd "$scratch" && pwd)
lock=/tmp/GRASS-suite.lock.d
while ! mkdir "$lock" 2>/dev/null; do sleep 2; done
trap 'rm -f "$lock/pid"; rmdir "$lock"' EXIT
printf '%s\n' "$$" > "$lock/pid"
sysctl vm.swapusage
find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRASS_TIMING=0 MallocLargeCache=0
printf 'command:'; printf ' %q' "$@"; printf '\n'
/usr/bin/time -l "$@" &
job=$!
(
  while kill -0 "$job" 2>/dev/null; do
    excess=$(ps -axo pid=,ppid=,rss= | awk -v root="$job" '
      { parent[$1]=$2; rss[$1]=$3 }
      END {
        for (pid in parent) {
          a=pid
          while (a>1 && a!=root) a=parent[a]
          if (a==root) { memory+=rss[pid]; children=children " " pid }
        }
        if (memory>10485760) print children
      }')
    if [ -n "$excess" ]; then
      echo '10 GiB RSS cap exceeded'
      kill -TERM $excess 2>/dev/null || true
      exit 77
    fi
    sleep 1
  done
) &
watchdog=$!
status=0
wait "$job" || status=$?
wait "$watchdog" || status=77
sysctl vm.swapusage
exit "$status"
