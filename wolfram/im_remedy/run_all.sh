#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
[[ -x "$watchdog" ]]
sysctl vm.swapusage || vm_stat
find /Library/Logs/DiagnosticReports -maxdepth 1 -name 'JetsamEvent-*.ips' -mtime -1 -print
# Estimate 0.5 GiB. The dispatcher watchdog caps the owned process tree at 2 GiB.
exec /usr/bin/time -l "$watchdog" -m 2 "$here/shared_moments.wl"
