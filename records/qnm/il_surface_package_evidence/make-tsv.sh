#!/bin/bash
# Disposable: D1/D2 root table of the IL surface package from the session logs (TSV with provenance header).
cd "$(dirname "$0")"
out=$1
O=/tmp/grass-il-trial-jets.1WcOLi/logs
{
  echo "# IL surface package D1/D2 roots. Tree 0694803 (switches) / D2 tree; base 2187a79 (V0 = trial-jet lane S3 logs)."
  echo "# Driver: trial-jet lane split_driver.f90 (frozen donor variant J), MDIV 41, trials (8,1) unless noted, 1 thread,"
  echo "# pointwise Muller 1e-12. Errors (%) vs OscillationTub: MPA1_SR 1930.496640 Hz/154.033036 ms, SLy_SRq"
  echo "# 2395.367965/129.283379, N1 2160.241528/149.396239 (rotating rows: no reference, err columns empty)."
  echo "# variant: V0 base, V1 T1, V2 +T2, V3 +T3, V4 +(c) = package (32c5095); t10 = trials (10,1); bg3201 = 3201 donor;
# VB = proposed revision (source-moment phase at the receiving node, pointwise route); _f4 / _p4 = l = 4 f / p1 modes."
# REV = the C-equation revision of Continuation 3 (all three terms, both routes).
  printf 'variant\tmodel\tdonor\tsdiv\tre_omega\tim_omega\tfrequency_hz\ttime_ms\tfrequency_err_pct\ttime_err_pct\tnodes\n'
  emit() { # variant model donor sdiv file
    awk -v v=$1 -v m=$2 -v d=$3 -v p=$4 'BEGIN{ref["ilmpa"]="1930.496640 154.033036"; ref["ilsly"]="2395.367965 129.283379";
      ref["ilsphere"]="2160.241528 149.396239"} /^IL /{t0=sqrt(1e-15/6.67408e-8); pi=atan2(0,-1); f=$6/(2*pi*t0);
      tau=1e3*t0/$7; fe=""; te=""; if (m in ref) {split(ref[m],r," "); fe=sprintf("%.5e",100*(f-r[1])/r[1]);
      te=sprintf("%.5e",100*(tau-r[2])/r[2])}; printf "%s\t%s\t%s\t%s\t%s\t%s\t%.6f\t%.6f\t%s\t%s\t%s,%s\n", v, m, d, p, $6, $7, f, tau, fe, te, $3, $4; exit}' $5
  }
  for p in 201 401 801; do
    emit V0 ilmpa 1601 $p $O/fixed-ilmpa-$p.log; emit V0 ilsly 1601 $p $O/fixed-ilsly-$p.log; emit V0 ilsphere 1601 $p $O/fixed-sphere-$p.log
    emit V0 il_axis099 1601 $p $O/fixed-rotroot-$p.log
  done
  for v in 1 2 3 4; do for m in ilmpa ilsly ilsphere; do for p in 201 401 801; do emit V$v $m 1601 $p logs/v$v-$m-$p.log; done; done; done
  for p in 201 401 801; do emit V4 il_axis099 1601 $p logs/v4-rot-$p.log; done
  for p in 401 801; do emit t10 ilsphere 1601 $p logs/t10-ilsphere-$p.log; done
  emit bg3201 ilsphere 3201 801 logs/bg3201-ilsphere-801.log; emit bg3201 ilsphere 3201 401 logs/bg3201-ilsphere-401.log
  emit bg3201_V0 ilsphere 3201 401 logs/bg3201base-ilsphere-401.log; emit bg3201_V0 ilsphere 3201 801 logs/bg3201base-ilsphere-801.log
  for m in f4 p4; do for p in 201 401 801; do emit V0_$m ilsphere_l4 1601 $p logs/wbase-$m-$p.log; emit V4_$m ilsphere_l4 1601 $p logs/wpack-$m-$p.log; done; done
  for m in ilmpa ilsly ilsphere; do for p in 201 401 801; do emit VB $m 1601 $p logs/vb-$m-$p.log; done; done
  for m in ilmpa ilsly ilsphere; do for p in 201 401 801; do emit REV $m 1601 $p logs/rev-$m-$p.log; done; done
  for p in 201 401 801; do emit REV il_axis099 1601 $p logs/rev-rot-$p.log; emit REV_f4 ilsphere_l4 1601 $p logs/wrev-f4-$p.log; emit REV_p4 ilsphere_l4 1601 $p logs/wrev-p4-$p.log; done
  for p in 401 801; do emit bg3201_REV ilsphere 3201 $p logs/bg3201rev-ilsphere-$p.log; done
  for p in 201 401 801; do emit bg3201_V0 ilsly 3201 $p logs/bg3201bases-ilsly-$p.log; emit bg3201_REV ilsly 3201 $p logs/bg3201rev-ilsly-$p.log; done
  for p in 201 401 801; do emit VB il_axis099 1601 $p logs/vb-rot-$p.log; emit VB_f4 ilsphere_l4 1601 $p logs/wphase-f4-$p.log; emit VB_p4 ilsphere_l4 1601 $p logs/wphase-p4-$p.log; done
} > "$out"
