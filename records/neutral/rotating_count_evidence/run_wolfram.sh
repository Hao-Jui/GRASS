#!/bin/bash
# Evidence wrapper: reuse existing RSS/swap guard and add the registered wall.
set -u
log=$1
script=$2
repo=/Users/horay/ptmp/GRASS-rotcount-20261115
start=$SECONDS
bash "$repo/records/neutral/static_tide_evidence/run_guard.sh" "$log" \
  /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 "$script" &
guard_pid=$!
wall_stop=0
while kill -0 "$guard_pid" 2>/dev/null; do
  if (( SECONDS-start >= 600 )); then
    ps -axo pid=,ppid= | awk -v root="$guard_pid" \
      '{p[$1]=$2} END {for(i in p){j=i;for(k=0;k<40&&j>1;k++){if(j==root){print i;break}j=p[j]}}}' > "${log}.owned_pids"
    printf 'WALL_STOP limit_seconds=600 guard_pid=%s\n' "$guard_pid" >> "$log"
    while read -r owned_pid; do kill -TERM "$owned_pid" 2>/dev/null || true; done < "${log}.owned_pids"
    sleep 2
    while read -r owned_pid; do kill -KILL "$owned_pid" 2>/dev/null || true; done < "${log}.owned_pids"
    wall_stop=1
    break
  fi
  sleep 1
done
wait "$guard_pid"
result=$?
if (( wall_stop )); then exit 124; fi
exit "$result"
