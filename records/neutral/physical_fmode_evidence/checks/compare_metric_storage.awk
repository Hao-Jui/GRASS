# Evidence only. Compare saved dense and banded solutions on fluid support.
# awk -f compare_metric_storage.awk dense.dat band.dat
/^#/ || NF != 9 { next }
NR == FNR {
  for (k=1;k<=9;k++) reference[FNR,k]=$k
  next
}
{
  if ($1!=reference[FNR,1] || $2!=reference[FNR,2]) exit 2
  if ($3<=0 || reference[FNR,3]<=0) next
  points++
  for (k=4;k<=9;k++) {
    value=reference[FNR,k]; if (value<0) value=-value
    if (value>scale[k]) scale[k]=value
    error=$k-reference[FNR,k]; if (error<0) error=-error
    if (error>difference[k]) difference[k]=error
  }
}
END {
  if (!points) exit 3
  printf "fluid_points=%d\n",points
  for (k=4;k<=9;k++) {
    relative=difference[k]/scale[k]
    printf "column%d relative_max_error=%.15g\n",k,relative
    if (relative>1e-8) failed=1
  }
  if (failed) exit 1
}
