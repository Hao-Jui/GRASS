#!/bin/bash
# Disposable: bar table base / D2 / revision from the session logs.
cd "$(dirname "$0")"
O=/tmp/grass-il-trial-jets.1WcOLi/logs
im() { awk '/^IL /{print $7; exit}' "$1"; }
re() { awk '/^IL /{print $6; exit}' "$1"; }
pct() { awk -v a="$1" -v b="$2" 'BEGIN{printf "%+.4e", 100*(a-b)/b}'; }
tau_err() { awk -v im="$1" -v ref="$2" 'BEGIN{t0=sqrt(1e-15/6.67408e-8); printf "%+.4e", 100*(1e3*t0/im-ref)/ref}'; }
echo "== damping-time error (%) base / D2 / revision"
for row in 'ilmpa fixed-ilmpa 154.033036' 'ilsly fixed-ilsly 129.283379' 'ilsphere fixed-sphere 149.396239'; do
  read -r m b ref <<< "$row"
  for p in 201 401 801; do
    echo "$m $p $(tau_err $(im $O/$b-$p.log) $ref) $(tau_err $(im logs/v4-$m-$p.log) $ref) $(tau_err $(im logs/rev-$m-$p.log) $ref)"
  done
done
echo "== N1 frequency error (%), 3201 donor: base / D2 / revision"
for p in 401 801; do
  hz() { awk '/^IL /{t0=sqrt(1e-15/6.67408e-8); pi=atan2(0,-1); printf "%.9f", $6/(2*pi*t0); exit}' "$1"; }
  echo "N1 $p $(pct $(hz logs/bg3201base-ilsphere-$p.log) 2160.241528) $(pct $(hz logs/bg3201-ilsphere-$p.log) 2160.241528) $(pct $(hz logs/bg3201rev-ilsphere-$p.log) 2160.241528)"
done
echo "== l = 4 Im (and % error vs OscillationTub f 8.99582e-8, p1 3.654599e-7): base / D2 / revision"
for row in 'f4 8.99582153e-8' 'p4 3.65459926e-7'; do
  read -r m ref <<< "$row"
  for p in 201 401 801; do
    b=$(im logs/wbase-$m-$p.log); d=$(im logs/wpack-$m-$p.log); r=$(im logs/wrev-$m-$p.log)
    echo "$m $p $b ($(pct $b $ref)) $d ($(pct $d $ref)) $r ($(pct $r $ref))"
  done
done
echo "== form vs pointwise (revision, MPA1 201)"
awk 'FNR==1{n++} /^IL /{r[n]=$6; i[n]=$7} END{printf "Re %.2e Im %.2e relative\n", (r[1]-r[2])/r[2], (i[1]-i[2])/i[2]}' logs/frev-ilmpa-201.log logs/rev-ilmpa-201.log
echo "== spherical survey m=+-2: roots, Im<0 roots"
for v in bases d2s rev; do for p in 201 401; do
  f=logs/sph-$v-survey-$p.log
  awk -v v=$v -v p=$p '/^SURVEY /{s=s" m="$2" status "$3" roots "$4" incomplete "$5} /^SURVEY_ROOT/{n++; if ($6<0) {neg++; list=list" "$2":"$5"/"$6}} END{printf "%s %s%s neg %d%s\n", v, p, s, neg, list}' $f
done; done
