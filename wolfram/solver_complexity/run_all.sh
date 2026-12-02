#!/bin/bash
# Dispatch serially. The watchdog monitors only descendants of this invocation.
set -euo pipefail
scope=solver_complexity
checks=(rounding_cell angular_minor support_chains endpoint_hat_jets material_channels trial_response weak_action kinetic_gram guard_count)
if [[ "${1:-}" == --survey-design ]]; then
  scope=survey_complexity
  checks=(arc_factor_remainder pivot_phase_lift capped_delay_gauge delay_cycle_minimax trial_block_hankel model_guard_sector hermite_disk_bound jensen_gram)
  shift
elif [[ "${1:-}" == --survey-contour ]]; then
  scope=survey_contour
  checks=(ellipse_pole_filter shell_phase_product matrix_chord_index annular_log_index jet_trapezoid_alias directional_pole_step)
  shift
fi
if (( $# )); then
  for name in "$@"; do
    registered=false
    for check in "${checks[@]}"; do
      if [[ "$name" == "$check" ]]; then registered=true; break; fi
    done
    if [[ "$registered" != true ]]; then
      printf 'Unknown identity %s for %s\n' "$name" "$scope" >&2
      exit 2
    fi
  done
  checks=("$@")
fi
wall_for() {
  case "$1" in
    material_channels|trial_response|weak_action|kinetic_gram) echo 45 ;;
    rounding_cell|angular_minor|support_chains|endpoint_hat_jets|guard_count) echo 30 ;;
    arc_factor_remainder|pivot_phase_lift|capped_delay_gauge|delay_cycle_minimax|trial_block_hankel|model_guard_sector|hermite_disk_bound|jensen_gram) echo 30 ;;
    ellipse_pole_filter|shell_phase_product|matrix_chord_index|annular_log_index|jet_trapezoid_alias|directional_pole_step) echo 30 ;;
    *) printf 'Unknown identity %s\n' "$1" >&2; return 2 ;;
  esac
}
reserved=0
for check in "${checks[@]}"; do
  wall=$(wall_for "$check")
  reserved=$((reserved + wall))
done
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout)
test -x "$watchdog"
test -x /Applications/Wolfram.app/Contents/MacOS/wolframscript
mkdir -p "$repo/build/${scope}_wolfram"
logs=$(mktemp -d "$repo/build/${scope}_wolfram/run.XXXXXX")
printf 'Logs %s\n' "$logs"
if [[ "$scope" == solver_complexity ]]; then
  lock=/tmp/GRASS-suite.lock.d
  while ! mkdir "$lock" 2>/dev/null; do
    if (( SECONDS >= 21600 - reserved )); then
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
fi
trap 'exit 130' INT
trap 'exit 143' TERM HUP
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
host_state() {
  /usr/sbin/sysctl vm.swapusage
  /usr/bin/vm_stat
  /usr/bin/find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
}
host_state > "$logs/host.before"
swap_pages() { awk '/^Swapouts:/ {gsub(/\./,"",$2); print $2}' "$1"; }
# Each proof uses small, exact expressions or rational matrices, estimated <1 GiB.
for check in "${checks[@]}"; do
  wall=$(wall_for "$check")
  pressure=$(/usr/sbin/sysctl -n kern.memorystatus_vm_pressure_level 2>/dev/null || true)
  if [[ "$pressure" =~ ^[0-9]+$ ]] && (( pressure > 1 )); then
    printf 'Host under memory pressure %s before %s. Logs %s\n' "$pressure" "$check" "$logs" >&2
    exit 1
  fi
  log="$logs/$check.log"
  rc=0
  /usr/bin/time -l "$timeout_cmd" -k 4s "$((wall-4))s" "$watchdog" -m 2 "$repo/wolfram/$scope/$check.wls" > "$log" 2>&1 || rc=$?
  host_state > "$logs/host.after"
  if grep -Eiq 'LICENSE-BLOCKED|no valid license|license could not be found|activation key|could not be activated' "$log"; then
    printf 'LICENSE-BLOCKED %s %s\n' "$check" "$log" >&2
    exit 1
  fi
  if [[ "$rc" != 0 ]] || ! grep -Fxq "PASS $check" "$log"; then
    printf 'FAIL %s exit %s log %s\n' "$check" "$rc" "$log" >&2
    exit 1
  fi
  if [[ "$(swap_pages "$logs/host.before")" != "$(swap_pages "$logs/host.after")" ]]; then
    printf 'Host swapouts increased during dispatch. Inspect %s\n' "$logs" >&2
    exit 1
  fi
  grep -E '^(PASS |wolfram_run:)' "$log"
done
printf '%d selected identities passed. Logs %s\n' "${#checks[@]}" "$logs"
