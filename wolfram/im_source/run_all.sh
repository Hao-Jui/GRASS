#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
timeout_cmd=$(command -v gtimeout || command -v timeout)
[[ -f /tmp/GRASS-machine-clear && -x "$watchdog" ]]
sysctl vm.swapusage || vm_stat
find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
# Estimated kernel RSS 0.5 GiB. The watchdog enforces a 2 GiB cap.
exec /usr/bin/time -l "$timeout_cmd" -k 4s 116s "$watchdog" -m 2 "$here/stencil_work.wl"
