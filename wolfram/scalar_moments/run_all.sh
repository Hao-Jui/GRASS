#!/bin/bash
set -eu

script_dir=$(cd "$(dirname "$0")" && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
log_dir="$script_dir/logs"
timeout_cmd=$(command -v gtimeout || command -v timeout || true)
if [[ ! -x "$watchdog" || -z "$timeout_cmd" ]]; then
  printf '%s\n' 'The Formosa watchdog and GNU timeout are required.' >&2
  exit 2
fi

mkdir -p "$log_dir"
{
  sysctl vm.swapusage
  find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
} >"$log_dir/host.log" 2>&1

status=0
checks=(w1_wronskian w2_split w3_closed_moments w4_quadrature
  w5_massless_and_scaling w6_radial_derivatives w7_wrong_variants w8_exterior_cutoff)
# One small kernel at a time, with a 2 GiB RSS cap. The outer cap includes startup and shutdown.
for check in "${checks[@]}"; do
  log="$log_dir/$check.log"
  check_status=0
  /usr/bin/time -l "$timeout_cmd" -k 4s 116s "$watchdog" -m 2 "$script_dir/$check.wls" >"$log" 2>&1 || check_status=$?
  if rg -qi 'LICENSE-BLOCKED|no valid license|license could not be found|activation key' "$log"; then
    printf 'FAIL %s gap=unknown (LICENSE-BLOCKED)\n' "$check" | tee -a "$log"
    exit 1
  fi
  if ! rg '^(PASS|FAIL) W[1-8] ' "$log"; then
    printf 'FAIL %s gap=unknown (exit %s)\n' "$check" "$check_status" | tee -a "$log"
    check_status=1
  fi
  if [[ "$check_status" -ne 0 ]] || ! rg -q '^PASS W[1-8] ' "$log"; then
    status=1
  fi
done
exit "$status"
