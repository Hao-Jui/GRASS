#!/bin/bash
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout)
sysctl vm.swapusage || vm_stat
find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
# The dispatcher runs one kernel, estimated below 1 GiB, capped at 2 GiB.
exec /usr/bin/time -l "$timeout_cmd" -k 4s 116s "$watchdog" -m 2 "$script_dir/paired_disk.wl"
