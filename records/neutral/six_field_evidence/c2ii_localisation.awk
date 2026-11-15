# Disposable reduction of the recorded trial-factor projection, no new solve.
!/^#/ {
  field=$1; zone=2
  if ($2<=8) zone=1
  if ($2>=198 && $2<=204) zone=3
  if ($2>=275) zone=4
  norm[field,zone]+=$4*$4
  high[field,zone]+=$5*$5
  if ($4>0 && $5/$4>maximum[field]) {
    maximum[field]=$5/$4; radial_index[field]=$2; position[field]=$3
  }
}
END {
  for(f=1;f<=2;f++) {
    for(z=1;z<=4;z++)
      printf "LOCAL field=%d zone=%d norm=%.15g high=%.15g\n",f,z,sqrt(norm[f,z]),sqrt(high[f,z])
    printf "MAX_FRACTION field=%d fraction=%.15g i=%d s=%.15g\n",f,maximum[f],radial_index[f],position[f]
  }
}
