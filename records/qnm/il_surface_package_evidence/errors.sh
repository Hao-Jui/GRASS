#!/bin/bash
# Usage: errors.sh <label> [grids]: signed Hz and damping-time errors (%) vs OscillationTub, order between grids.
cd "$(dirname "$0")"
label=$1; grids=${2:-"201 401 801"}
for row in 'ilmpa 1930.496640 154.033036' 'ilsly 2395.367965 129.283379' 'ilsphere 2160.241528 149.396239'; do
  read -r model fr tr <<< "$row"
  for p in $grids; do
    f=logs/$label-$model-$p.log
    [[ -f $f ]] || continue
    awk -v m=$model -v p=$p -v fr=$fr -v tr=$tr -v lab=$label '/^IL /{t0=sqrt(1e-15/6.67408e-8); pi=atan2(0,-1);
      f=$6/(2*pi*t0); tau=1e3*t0/$7; printf "%s %-8s %4d %.6f / %.6f  %+.4e / %+.4e\n", lab, m, p, f, tau, 100*(f-fr)/fr, 100*(tau-tr)/tr}' $f
  done
done
