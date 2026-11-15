#!/bin/zsh
# disposable evidence tool: secant on lambda(axis_ratio) with the physical_f_mode_driver
# versioned copy of ../m2_mpa1_mb2_evidence/rows_secant.zsh: up to 8 iterations, step bar 2e-6; usage: secant.zsh <driver> <base.nml> <tag> <r0> <r1>
drv=$1; base=$2; tag=$3; r0=$4; r1=$5
S=${base:h}/..
run() { # $1 ratio -> prints "ratio Omega TW lambda"
  sed -E "s/axis_ratio=[0-9.eE+-]+/axis_ratio=$1/" $base > $S/nml/${tag}_$1.nml
  $drv $S/nml/${tag}_$1.nml > $S/secant_logs/${tag}_$1.log 2>&1 || { echo "run failed $1" >&2; return 1; }
  awk '/^PHYSICAL_RESULT/{print $3, $4, $5, $6}' $S/secant_logs/${tag}_$1.log
}
mkdir -p $S/secant_logs
a=($(run $r0)); echo "$tag run1 $a"
b=($(run $r1)); echo "$tag run2 $b"
for n in 3 4 5 6 7 8; do
  rn=$(awk -v x0=${a[1]} -v f0=${a[4]} -v x1=${b[1]} -v f1=${b[4]} 'BEGIN{printf "%.10f", x1-f1*(x1-x0)/(f1-f0)}')
  step=$(awk -v x=$rn -v y=${b[1]} 'BEGIN{d=x-y; if(d<0)d=-d; print d}')
  c=($(run $rn)); echo "$tag run$n $c step $step"
  a=($b); b=($c)
  awk -v s=$step 'BEGIN{exit !(s<2e-6)}' && break
done
