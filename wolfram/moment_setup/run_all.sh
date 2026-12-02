#!/bin/bash
# Dispatcher entry point. Log one exact-arithmetic check per kernel.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout)
test -x "$watchdog"
test -x /Applications/Wolfram.app/Contents/MacOS/wolframscript
mkdir -p "$repo/build/moment_setup_wolfram"
logs=$(mktemp -d "$repo/build/moment_setup_wolfram/run.XXXXXX")
lock=/tmp/GRASS-suite.lock.d
printf 'Logs %s\n' "$logs"
while ! mkdir "$lock" 2>/dev/null; do
  # Reserve all three registered walls. Only the holder releases its lock.
  if (( SECONDS >= 14400 - 105 )); then
    printf 'Suite lock still held at the dispatch deadline: %s\n' "$lock" >&2
    exit 124
  fi
  sleep 2
done
release() {
  if [[ "$(cat "$lock/pid" 2>/dev/null)" == "$$" ]]; then
    rm -f "$lock/pid"
    rmdir "$lock"
  fi
}
printf '%s\n' "$$" > "$lock/pid"
trap release EXIT
trap 'exit 130' INT
trap 'exit 143' TERM HUP
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
capture_host() {
  /usr/sbin/sysctl vm.swapusage
  /usr/bin/vm_stat
  find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
  pgrep -x WolframKernel || true
}
capture_host > "$logs/host.before"
if pgrep -x WolframKernel > "$logs/kernels.before"; then
  printf 'Existing Wolfram kernel; inspect %s before dispatch\n' "$logs/kernels.before" >&2
  exit 1
fi
# Each check has exact polynomials of degree <= 14 or one rational-power simplification.
# Estimate <1 GiB from bounded expressions and kernel startup. The watchdog caps at 2 GiB.
for check in tail_shift split_projection interpolation_remainder; do
  case "$check" in
    split_projection) wall=45 ;;
    *) wall=30 ;;
  esac
  log="$logs/$check.log"
  rc=0
  /usr/bin/time -l "$timeout_cmd" -k 4s "$((wall-4))s" "$watchdog" -m 2 "$here/$check.wls" >"$log" 2>&1 || rc=$?
  capture_host > "$logs/host.after"
  if grep -Eiq 'LICENSE-BLOCKED|no valid license|license could not be found|activation key|could not be activated' "$log"; then
    printf 'LICENSE-BLOCKED %s %s\n' "$check" "$log" >&2
    exit 1
  fi
  if [[ "$rc" != 0 ]] || ! grep -Fxq "PASS $check" "$log"; then
    printf 'FAIL %s exit %s log %s\n' "$check" "$rc" "$log" >&2
    exit 1
  fi
  grep -E '^(PASS |whole_minus_halves|wolfram_run:)' "$log"
done
if pgrep -x WolframKernel > "$logs/kernels.after"; then
  printf 'Kernel PIDs still present; inspect %s and host.before\n' "$logs/kernels.after" >&2
  exit 1
fi
printf 'All three checks passed. Logs %s\n' "$logs"
