#!/bin/bash
set -euo pipefail

if [[ ${1:-} == --help ]]; then
  printf '%s\n' 'Run the five IL differential-rotation checks sequentially.' \
    'Each Wolfram invocation has a 120 s wall and a 2 GiB RSS watchdog.'
  exit 0
fi
if [[ $# != 0 ]]; then
  printf '%s\n' 'Usage: run_all.sh [--help]' >&2
  exit 2
fi

script_dir=$(cd "$(dirname "$0")" && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout || true)
if [[ ! -x "$watchdog" || -z "$timeout_cmd" ]]; then
  printf '%s\n' 'IL_DIFF_RUNNER=FAIL requires the Formosa RSS watchdog and GNU timeout' >&2
  exit 2
fi

section_log=$(mktemp -t grass_il_differential)
trap 'rm -f "$section_log"' EXIT
printf '%s\n' 'IL_DIFF_HOST_BEFORE'
sysctl vm.swapusage
find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
pgrep -x WolframKernel || true

batch_status=0
for section in reduction inverse uniform corotation weak-form; do
  printf 'IL_DIFF_DISPATCH=%s\n' "$section"
  section_status=0
  /usr/bin/time -l "$timeout_cmd" -k 4s 116s "$watchdog" -m 2 \
    "$script_dir/il_differential.wl" "$section" >"$section_log" 2>&1 || section_status=$?
  cat "$section_log"
  if rg -qi 'LICENSE[- ]BLOCKED|could not find a valid.*licen[cs]e|no valid (password|licen[cs]e)|licen[cs]e (error|not found)' "$section_log"; then
    printf 'IL_DIFF_STOP=LICENSE-BLOCKED section=%s\n' "$section" >&2
    exit 3
  fi
  if [[ $section_status == 0 ]] && ! rg -qx "IL_DIFF_PASS=$section" "$section_log"; then
    section_status=1
  fi
  printf 'IL_DIFF_STATUS=%s exit=%s\n' "$section" "$section_status"
  if [[ $section_status == 137 ]] || rg -q 'MEMCAP-KILLED' "$section_log"; then
    exit 137
  fi
  if [[ $section_status != 0 && $batch_status == 0 ]]; then
    batch_status=$section_status
  fi
done

printf '%s\n' 'IL_DIFF_HOST_AFTER'
sysctl vm.swapusage
pgrep -x WolframKernel || true
printf 'IL_DIFF_BATCH_EXIT=%s\n' "$batch_status"
exit "$batch_status"
