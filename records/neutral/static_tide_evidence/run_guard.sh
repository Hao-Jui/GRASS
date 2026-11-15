#!/bin/bash
# Disposable evidence harness: bounds only the command's own process tree.
set -u
log=$1
shift
swap_start=$(sysctl vm.swapusage | awk '{sub(/M/,"",$7); print $7}')
/usr/bin/time -l "$@" > "$log" 2>&1 &
job_pid=$!
snapshot="${log}.processes"
peak_kib=0
stop=0
while kill -0 "$job_pid" 2>/dev/null; do
  ps -axo pid=,ppid=,rss= > "$snapshot"
  tree=$(awk -v root="$job_pid" '{p[$1]=$2;r[$1]=$3} END {for (i in p) {j=i; for(k=0;k<30 && j>1;k++) {if(j==root){print i,r[i];break} j=p[j]}}}' "$snapshot")
  rss=$(printf '%s\n' "$tree" | awk '{s+=$2} END {print s+0}')
  if [ "$rss" -gt "$peak_kib" ]; then peak_kib=$rss; fi
  swap_now=$(sysctl vm.swapusage | awk '{sub(/M/,"",$7); print $7}')
  growth=$(awk -v a="$swap_start" -v b="$swap_now" 'BEGIN{print (b>a)}')
  if [ "$rss" -gt 10485760 ] || [ "$growth" = 1 ]; then
    printf 'RESOURCE_STOP rss_KiB=%s swap_start_MiB=%s swap_now_MiB=%s\n' "$rss" "$swap_start" "$swap_now" >> "$log"
    printf '%s\n' "$tree" | while read -r child_pid child_rss; do kill -TERM "$child_pid" 2>/dev/null || true; done
    stop=1
    break
  fi
  sleep 0.25
done
wait "$job_pid"
result=$?
rm -f "$snapshot"
printf 'GUARD peak_tree_KiB=%s swap_start_MiB=%s swap_end_MiB=%s\n' "$peak_kib" "$swap_start" "$(sysctl vm.swapusage | awk '{sub(/M/,"",$7); print $7}')" >> "$log"
if [ "$stop" = 1 ]; then exit 124; fi
exit "$result"
