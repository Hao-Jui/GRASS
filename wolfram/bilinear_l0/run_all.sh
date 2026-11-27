#!/bin/bash
set -eu

script_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(cd "$script_dir/../.." && pwd)
log_dir="$repo_dir/build-test/bilinear_l0/wolfram"
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout || true)
if [[ ! -x "$watchdog" || -z "$timeout_cmd" ]]; then
  printf '%s\n' 'FAIL runner requires the Formosa RSS watchdog and GNU timeout' >&2
  exit 2
fi

mkdir -p "$log_dir"
capture_host() {
  sysctl vm.swapusage || true
  vm_stat
  find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
  pgrep -l WolframKernel || true
}
capture_host >"$log_dir/host.before.log" 2>&1
trap 'capture_host >"$log_dir/host.after.log" 2>&1' EXIT

checks=(a_euler_lagrange b_hermitian c_surface d_infinity e_centre)
labels=(a b c d e)
status=0
# One kernel at a time. Estimated memory 1 GiB with no history. Enforce the
# requested 10 GiB RSS and 120 s wall limits, including startup and shutdown.
for ((index=0; index<${#checks[@]}; index++)); do
  check=${checks[index]}
  label=${labels[index]}
  log="$log_dir/$check.log"
  check_status=0
  /usr/bin/time -l "$timeout_cmd" -k 4s 116s "$watchdog" -m 10 "$script_dir/$check.wls" >"$log" 2>&1 || check_status=$?
  if rg -qi 'LICENSE-BLOCKED|no valid license|license could not be found|activation key' "$log"; then
    printf 'FAIL A(%s) LICENSE-BLOCKED\n' "$label" | tee -a "$log"
    exit 1
  fi
  rg '^(PASS|FAIL) ' "$log" || true
  if [[ "$check_status" -ne 0 ]] || ! rg -Fqx "PASS A($label) ALL" "$log"; then
    printf 'FAIL A(%s) runner exit=%s log=%s\n' "$label" "$check_status" "$log"
    status=1
  fi
done
exit "$status"
