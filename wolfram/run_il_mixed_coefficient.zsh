#!/bin/zsh
set -euo pipefail
setopt multios

script_dir=${0:A:h}
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
# The Formosa watchdog launches /Applications/Wolfram.app/Contents/MacOS/wolframscript.
# Mirror the combined log to stdout while grep consumes the full stream.
{
  { /usr/bin/time -l "$watchdog" -m 2 "$script_dir/egal_il_mixed_coefficient.wl" 2>&1; } >&3 |
    grep -Fx 'IL_MIXED=PASS' >/dev/null
} 3>&1
