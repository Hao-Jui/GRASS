#!/bin/bash
set -euo pipefail
lock=/tmp/GRASS-suite.lock.d
label=$1
shift
while ! mkdir "$lock" 2>/dev/null; do
  pid=$(cat "$lock/pid" 2>/dev/null || true)
  if [[ "$pid" =~ ^[1-9][0-9]*$ ]] && ! kill -0 "$pid" 2>/dev/null; then
    if [[ $(cat "$lock/pid" 2>/dev/null || true) == "$pid" ]] && ! kill -0 "$pid" 2>/dev/null; then
      rm -f "$lock/pid"
      rmdir "$lock" 2>/dev/null || true
    fi
  fi
  sleep 2
done
printf '%s\n' "$$" > "$lock/pid"
job=
descendants=
cleanup() {
  if [[ -n "$job" ]] && kill -0 "$job" 2>/dev/null; then
    kill -TERM $descendants "$job" 2>/dev/null || true
    wait "$job" || true
  fi
  if [[ $(cat "$lock/pid" 2>/dev/null || true) == "$$" ]]; then
    rm "$lock/pid"
    rmdir "$lock"
  fi
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MallocLargeCache=0
printf 'LOCKED %s %s\n' "$label" "$(date -Iseconds)"
uptime
sysctl vm.swapusage
swapouts() { vm_stat | awk '/^Swapouts:/ {sub(/\.$/,"",$2); print $2}'; }
start_swapouts=$(swapouts)
/usr/bin/time -l "$@" &
job=$!
peak=0
while kill -0 "$job" 2>/dev/null; do
  read -r rss descendants < <(ps -ax -o pid=,ppid=,rss= | awk -v root="$job" '
    { parent[$1]=$2; rss[$1]=$3 }
    END {
      for (pid in parent) {
        p=pid
        while (p != root && p > 1 && p in parent) p=parent[p]
        if (p == root) { total+=rss[pid]; if (pid != root) list=list " " pid }
      }
      print total+0, list
    }')
  if ((rss > peak)); then peak=$rss; fi
  if ((rss >= 10*1024*1024)); then
    printf 'GRASS process tree crossed 10 GiB (%s KiB)\n' "$rss" >&2
    exit 127
  fi
  if [[ $(swapouts) != "$start_swapouts" ]]; then
    printf 'Host swapouts advanced; stopping %s\n' "$label" >&2
    exit 127
  fi
  sleep 1
done
status=0
wait "$job" || status=$?
job=
printf 'WATCHDOG peak KiB %s\n' "$peak"
end_swapouts=$(swapouts)
printf 'HOST_SWAPOUT_DELTA %s\n' "$((end_swapouts-start_swapouts))"
if ((end_swapouts != start_swapouts)); then exit 127; fi
exit "$status"
