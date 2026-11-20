# disposable evidence tooling (zsh/awk), concatenated: run_job, parse_row, ladder, nonrot_rows, assemble, queue scripts

#!/bin/zsh
# disposable job runner: run_job.zsh label args...   (args after label go to build/tests/test_potential_qnm)
cd /Users/horay/ptmp/GRASS.wt/qnm_lane5 || exit 99
S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/15c1acf3-ef77-40c1-9de9-f615e72cefd8/scratchpad
label=$1; shift
log=$S/logs/$label.log
so0=$(vm_stat | awk '/Swapouts/ {gsub("\\.","",$2); print $2}')
t0=$(date +%s)
{ echo "=== $label"; echo "CWD $PWD"; echo "START $(date -Iseconds)"; echo "COMMAND build/tests/test_potential_qnm $*"; sysctl vm.swapusage; } > $log
env OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MallocLargeCache=0 GFORTRAN_UNBUFFERED_ALL=1 /usr/bin/time -l build/tests/test_potential_qnm "$@" >> $log 2>&1
rc=$?
so1=$(vm_stat | awk '/Swapouts/ {gsub("\\.","",$2); print $2}')
echo "MEASURE exit=$rc wall_s=$(( $(date +%s)-t0 )) swapouts_delta=$((so1-so0))" >> $log
#!/bin/zsh
# disposable: parse_row.zsh log  -> one tab-separated row (empty output when the log has no converged root)
log=$1
awk '
/^PQNM_MODEL/ { sub(/^[^:]*:/, ""); for (i=1;i<=10;i++) mod[i]=$i; have_mod=1 }
/^PQNM_SPIN/  { spin_omega=$(NF-2) }
/^PQNM_ROOT omega/ { re=$3; im=$4; it=$6; st=$8 }
/^PQNM_ROOT last step/ { iso=$(NF-4); marg=$NF; for(i=1;i<=NF;i++){ if($i=="|mu2/mu1|") iso=$(i+1); if($i=="margin") marg=$(i+1) } }
/^PQNM_RESIDUAL/ { red=$3; rc=$NF }
/^PQNM_CLASSIFY/ { lor=$4; for(i=1;i<=NF;i++){ if($i=="TT") tt=$(i+2) } }
/^PQNM_STEP/ { for(i=1;i<=NF;i++){ if($i=="m") m=$(i+1); if($i=="projection") rm=$(i+2); if($i=="admitted") adm=$(i+1); if($i=="l4/l2") l4=$(i+1) } }
/^PQNM_NODES/ { ne=$(NF-1); np=$NF }
END {
  if (!have_mod || re=="" || st!=0) exit 1
  gsub(/T/,"1",adm); gsub(/F/,"0",adm)
  fac=8169.50426892599
  printf "%.6f\t%.12e\t%.9f\t%.9f\t%.6f\t%.6f\t%.9f\t%.9f\t%s\t%.9f\t%.9e\t%s\t%s\t%s\t%s\t%s\t%s", mod[1], mod[2], mod[3], mod[4], mod[5], mod[6], mod[7], mod[8], m, re*fac/(2*3.14159265358979323846), im*fac, re, im, marg, red, iso, adm
  printf "\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.9e\n", rm, ne, np, l4, lor, tt, rc, it, spin_omega, (im!=0? 1/(im*fac) : 0)
}' $log
#!/bin/zsh
# disposable: ladder.zsh m axis...   continues branch m (+2 -> state_p, -2 -> state_m) with the quadratic predictor.
# state file: lines "Omega_e Re_omega Im_omega" ascending; rows file: parse_row output + log label.
S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/15c1acf3-ef77-40c1-9de9-f615e72cefd8/scratchpad
W=/Users/horay/ptmp/GRASS.wt/qnm_lane5
cd $W || exit 99
m=$1; shift
tag=p; [[ $m == -2 ]] && tag=m
state=$S/state_$tag.txt; rows=$S/rows_$tag.tsv
for axis in "$@"; do
  label=${tag}_$axis
  n=$(wc -l < $state)
  last=$(tail -1 $state)
  seed_re=$(echo $last | awk '{print $2}'); seed_im=$(echo $last | awk '{print $3}')
  nml=$S/nml_$label.nml
  if (( n >= 3 )); then
    pts=$(tail -3 $state)
    spins=$(echo $pts | awk '{printf "%s%s", (NR>1?",":""), $1}')
    roots=$(echo $pts | awk '{printf "%s(%s,%s)", (NR>1?",":""), $2, $3}')
    awk -v sp="$spins" -v rt="$roots" '$0=="/"{print " predictor_spins=" sp ", predictor_roots=" rt} {print}' tests/qnm/potential_qnm_mpa1.nml > $nml
  else
    cp tests/qnm/potential_qnm_mpa1.nml $nml
  fi
  $S/run_job.zsh $label $nml single 401 8 8 $seed_re $seed_im $axis $m
  log=$S/logs/$label.log
  if grep -qE "stalled|cannot be reached|goal not reached|ERROR STOP|Error termination|brent_core" $log; then echo "STOP $label: failure text in log" >> $S/ladder_status.txt; exit 3; fi
  row=$($S/parse_row.zsh $log)
  if [[ -z "$row" ]]; then echo "STOP $label: no converged root" >> $S/ladder_status.txt; exit 4; fi
  echo "$row\t$label" >> $rows
  adm=$(echo $row | awk -F'\t' '{print $17}')
  if [[ $adm != 1 ]]; then echo "STOP $label: admitted=$adm" >> $S/ladder_status.txt; exit 5; fi
  echo $row | awk -F'\t' '{printf "%s %s %s\n", $20+0, $12, $13}' > /dev/null
  oe=$(grep "^PQNM_SPIN" $log | tail -1 | awk '{print $(NF-2)}')
  rr=$(grep "^PQNM_ROOT omega" $log | tail -1 | awk '{print $3}'); ri=$(grep "^PQNM_ROOT omega" $log | tail -1 | awk '{print $4}')
  echo "$oe $rr $ri" >> $state
  echo "OK $label" >> $S/ladder_status.txt
done
#!/bin/zsh
# disposable: two nonrotating rows (m=+2, m=-2) from the mirror log (parse_row columns 1-17 then 18-27 + label)
log=$1
awk '
/^PQNM_MODEL/ { sub(/^[^:]*:/, ""); for (i=1;i<=10;i++) mod[i]=$i }
/^PQNM_ROOT omega/ { b++; re[b]=$3; im[b]=$4; it[b]=$6; st[b]=$8 }
/^PQNM_ROOT last step/ { for(i=1;i<=NF;i++){ if($i=="|mu2/mu1|") iso[b]=$(i+1); if($i=="margin") mg[b]=$(i+1) } }
/^PQNM_RESIDUAL/ { red[b]=$3; rc[b]=$NF }
/^PQNM_CLASSIFY/ { lor[b]=$4; for(i=1;i<=NF;i++){ if($i=="TT") tt[b]=$(i+2) } }
END {
  fac=8169.50426892599
  for (k=1;k<=2;k++) {
    m = (k==1? 2 : -2)
    printf "%.6f\t%.12e\t%.9f\t%.9f\t%.6f\t%.6f\t%.9f\t%.9f\t%s\t%.9f\t%.9e\t%s\t%s\t%s\t%s\t%s\t%s", mod[1], mod[2], mod[3], mod[4], mod[5], 0, 0, 0, m, re[k]*fac/(2*3.14159265358979323846), im[k]*fac, re[k], im[k], mg[k], red[k], iso[k], 1
    printf "\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%.9e\tnonrot_mirror_m%s\n", "NaN", "NA", "NA", "NA", lor[k], tt[k], rc[k], it[k], 0, 1/(im[k]*fac), m
  }
}' $log
#!/bin/zsh
# disposable: assemble the deliverable TSV into $1
S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/15c1acf3-ef77-40c1-9de9-f615e72cefd8/scratchpad
out=$1
{
cat $S/tsv_header.txt
printf "axis_ratio\te_c_gcm3\tMb_Msun\tM_Msun\tR_e_areal_km\tOmega_e_over_2pi_Hz\tOmega_e_over_OmegaK\tT_over_W\tm\tRe_omega_over_2pi_Hz\tIm_omega_per_s\tRe_omega_code\tIm_omega_code\tadmission_margin\treduced_residual\tisolation\tadmitted\tangular_ok\treal_projection_margin\tnodes_equatorial\tnodes_polar\ttrial_ratio_l4_l2\tlorenz_ratio\ttt_ratio\trcond\tmueller_iterations\tOmega_e_code\tdamping_time_s\tlabel\n"
# angular_ok: inserted after column 17; admitted rows 1, refused rows 0
ins() { awk -F'\t' -v OFS='\t' '{a=($17==1?1:0); print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$14,$15,$16,$17,a,$18,$19,$20,$21,$22,$23,$24,$25,$26,$27,$28}'; }
$S/nonrot_rows.zsh $S/logs/k7_mirror.log | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$14,$15,$16,$17,1,$18,$19,$20,$21,$22,$23,$24,$25,$26,$27,$28}'
ins < $S/rows_p.tsv
ins < $S/rows_m.tsv
} > $out
#!/bin/zsh
S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/15c1acf3-ef77-40c1-9de9-f615e72cefd8/scratchpad
W=/Users/horay/ptmp/GRASS.wt/qnm_lane5
cd $W
$S/run_job.zsh k8_jmax10 tests/qnm/potential_qnm_mpa1.nml root 401 8 10 1.4404598259775 0.00052651997344583
$S/run_job.zsh k7_mirror tests/qnm/potential_qnm_mpa1.nml mirror 401 8 8 1.4404598259775 0.00052651997344583
$S/run_job.zsh scanA $S/scan_A.nml equilibrium
$S/run_job.zsh scanB $S/scan_B.nml equilibrium
#!/bin/zsh
S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/15c1acf3-ef77-40c1-9de9-f615e72cefd8/scratchpad
cd /Users/horay/ptmp/GRASS.wt/qnm_lane5
N=tests/qnm/potential_qnm_mpa1.nml
$S/run_job.zsh k4_nmu10_0.84 $N single 401 10 8 3.6645570779739E-01 9.7312447652193E-07 0.84 2
$S/run_job.zsh k4_nmu10_0.54 $N single 401 10 8 -4.3940618960659E-01 -5.7383190778086E-06 0.54 2
$S/run_job.zsh k5_sdiv201_0.84 $N single 201 8 8 3.6645570779739E-01 9.7312447652193E-07 0.8400358 2
$S/run_job.zsh k6_conjugate_0.84 $N conjugate 401 8 8 3.6645570779739E-01 9.7312447652193E-07 0.84
#!/bin/zsh
S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/15c1acf3-ef77-40c1-9de9-f615e72cefd8/scratchpad
cd /Users/horay/ptmp/GRASS.wt/qnm_lane5
while pgrep -f q2.zsh > /dev/null; do sleep 5; done
N=tests/qnm/potential_qnm_mpa1.nml
$S/run_job.zsh nonrot_sdiv201 $N root 201 8 8 1.4404598260069 0.00052651997328831
$S/run_job.zsh k4_nmu10_m-2_0.88 $N single 401 10 8 1.9615106380148E+00 5.4592597060653E-03 0.88 -2
$S/run_job.zsh k1_final tests/qnm/potential_qnm_rapid.nml single 401 8 8 1.1433556259 0.00011175878 0.96 2
