#!/bin/bash
# Disposable guard. No solver logic; kill only descendants of this invocation.
set -u
label=$1; shift
start=$(date +%s)
swap_before=$(vm_stat | awk '/Swapouts:/{gsub("\\.","",$2);print $2}')
/usr/bin/time -l -o "$label.time" "$@" >"$label.log" 2>&1 &
runner=$!
peak=0; reason=ok
while kill -0 "$runner" 2>/dev/null; do
  tree=$(ps -axo pid=,ppid=,rss= | awk -v root="$runner" '{p[NR]=$1; pp[$1]=$2; rss[$1]=$3} END {alive[root]=1; change=1; while(change) {change=0; for(i=1;i<=NR;i++) if(!alive[p[i]] && alive[pp[p[i]]]) {alive[p[i]]=1;change=1}} for(i in alive) if(alive[i]) print i,rss[i]}')
  total=$(printf '%s\n' "$tree" | awk '{n+=$2} END {print n+0}')
  if ((total > peak)); then peak=$total; fi
  swap_now=$(vm_stat | awk '/Swapouts:/{gsub("\\.","",$2);print $2}')
  elapsed=$(($(date +%s)-start))
  if ((total > 2097152 || elapsed >= 595 || swap_now > swap_before)); then
    reason="limit rss_kib=$total elapsed=$elapsed swapouts=$swap_before:$swap_now"
    for owned in $(printf '%s\n' "$tree" | awk '{print $1}'); do kill -TERM "$owned" 2>/dev/null || true; done
    break
  fi
  sleep 2
done
wait "$runner"; rc=$?
printf 'GUARD status=%s exit=%s wall_s=%s peak_tree_KiB=%s swapouts=%s:%s\n' "$reason" "$rc" "$(($(date +%s)-start))" "$peak" "$swap_before" "$(vm_stat | awk '/Swapouts:/{gsub("\\.","",$2);print $2}')" >> "$label.time"
exit "$rc"
