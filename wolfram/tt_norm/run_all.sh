#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout)
[[ -x "$watchdog" ]]

scratch=$(mktemp -d /tmp/GRASS-tt-norm.wolfram.XXXXXX)
trap 'rm -f "$scratch/evidence/locked.sh"; rmdir "$scratch/evidence" "$scratch"' EXIT
tar -xf "$repo/records/qnm/pole_formulation_design_evidence.tar.zst" -C "$scratch" evidence/locked.sh
printf -v launch '%q ' bash -s -- "$here/normalisation.wl" "$watchdog" "$timeout_cmd"
LOCK_CWD="$here" bash "$scratch/evidence/locked.sh" "$launch" <<'BATCH'
set -euo pipefail
sysctl vm.swapusage
find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
swap_before=$(vm_stat | awk '/^Swapouts:/ {sub(/\.$/, "", $2); print $2}')
[[ -n "$swap_before" ]]
printf 'Estimated peak RSS 0.5 GiB. Watchdog cap 2 GiB.\n'
status=0
/usr/bin/time -l "$3" -k 4s 116s "$2" -m 2 "$1" </dev/null || status=$?
swap_after=$(vm_stat | awk '/^Swapouts:/ {sub(/\.$/, "", $2); print $2}')
[[ -n "$swap_after" ]]
printf 'HOST_SWAPOUT_DELTA %s\n' "$((swap_after-swap_before))"
if [[ "$swap_after" != "$swap_before" ]]; then exit 125; fi
exit "$status"
BATCH
