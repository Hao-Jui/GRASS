#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
logs="$repo/build-test/surface_basis/wolfram"
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout)
test -x "$watchdog"
mkdir -p "$logs"
capture_host() {
  sysctl vm.swapusage || true
  vm_stat
  find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
  pgrep -l WolframKernel || true
}
capture_host >"$logs/host.before.log" 2>&1
trap 'capture_host >"$logs/host.after.log" 2>&1' EXIT
swapouts=$(awk '/^Swapouts:/ {print $2+0}' "$logs/host.before.log")
test -n "$swapouts"
# One kernel per identity. Expected tree RSS <1 GiB from the archived A(c) check.
for check in tail_response displacement_coefficient bubble_primitive stencil_pair; do
  log="$logs/$check.log"
  code=0
  /usr/bin/time -l "$timeout_cmd" -k 4s 56s "$watchdog" -m 10 "$here/$check.wls" >"$log" 2>&1 || code=$?
  if rg -qi 'LICENSE-BLOCKED|no valid license|license could not be found|activation key' "$log"; then
    printf 'LICENSE-BLOCKED %s\n' "$check" | tee -a "$log"
    exit 1
  fi
  rg '^(PASS |TAIL_|DISPLACEMENT_|BUBBLE_|STENCIL_)' "$log" || true
  if [[ "$code" -ne 0 ]] || ! rg -Fqx "PASS $check" "$log"; then
    printf 'FAIL %s exit=%s log=%s\n' "$check" "$code" "$log"
    exit 1
  fi
  current_swapouts=$(vm_stat | awk '/^Swapouts:/ {print $2+0}')
  if [[ "$current_swapouts" != "$swapouts" ]]; then
    printf 'FAIL %s swapouts=%s baseline=%s\n' "$check" "$current_swapouts" "$swapouts" | tee -a "$log"
    exit 1
  fi
done
