#!/bin/zsh
set -eu
setopt PIPE_FAIL
unsetopt BG_NICE
lock=/tmp/GRASS-suite.lock.d
label=$1
estimate_gib=$2
output=$3
shift 3

owner=''
while ! mkdir "$lock" 2>/dev/null; do
  owner=''
  [[ ! -f "$lock/pid" ]] || owner=$(cat "$lock/pid" 2>/dev/null || true)
  if [[ "$owner" == <1-> ]] && ! kill -0 "$owner" 2>/dev/null; then
    if [[ $(cat "$lock/pid" 2>/dev/null || true) == "$owner" ]]; then
      rm -f "$lock/pid"
      rmdir "$lock" 2>/dev/null || true
    fi
  fi
  sleep 3
done
print -r -- $$ > "$lock/pid"
timer_pid=''
cleanup() {
  if [[ -n "$timer_pid" ]]; then
    kill -TERM "$timer_pid" 2>/dev/null || true
  fi
  if [[ $(cat "$lock/pid" 2>/dev/null || true) == $$ ]]; then
    rm -f "$lock/pid"
    rmdir "$lock"
  fi
}
trap cleanup EXIT
trap 'exit 130' INT TERM

export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MallocLargeCache=0
{
  print -r -- "label=$label estimated_peak_GiB=$estimate_gib loaded_host=yes"
  print -r -- "command=${(j: :)${(q)@}}"
  /usr/sbin/sysctl vm.swapusage || true
  /usr/bin/vm_stat | /usr/bin/tail -n 4
} > "$output.time" 2>&1
/usr/bin/time -l "$@" > "$output" 2>> "$output.time" &
timer_pid=$!
peak_kib=0
while kill -0 "$timer_pid" 2>/dev/null; do
  sample=$(/bin/ps -axo pid=,ppid=,rss= | /usr/bin/awk -v root="$timer_pid" '
    { parent[$1] = $2; rss[$1] = $3 }
    END {
      for (pid in parent) {
        p = pid
        while (p in parent && p != root && p != 1) p = parent[p]
        if (p == root) { total += rss[pid]; print pid }
      }
      print total + 0
    }')
  rss_kib=${sample##*$'\n'}
  (( rss_kib <= peak_kib )) || peak_kib=$rss_kib
  if (( rss_kib >= 10485760 )); then
    print -r -- "RSS_STOP sampled_kib=$rss_kib" >> "$output.time"
    job_pids=${sample%$'\n'*}
    kill -TERM ${(f)job_pids} 2>/dev/null || true
    wait "$timer_pid" 2>/dev/null || true
    timer_pid=''
    exit 75
  fi
  sleep 1
done
code=0
wait "$timer_pid" || code=$?
timer_pid=''
print -r -- "sampled_tree_peak_kib=$peak_kib exit=$code" >> "$output.time"
exit "$code"
