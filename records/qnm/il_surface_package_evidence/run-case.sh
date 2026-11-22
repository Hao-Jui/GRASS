#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
binary=$1
tag=$2
model=$3
stage=$4
variant=$5
donor=$6
receiver=$7
axis=${8:--1.}
seed_re=${9:-1.41540526786568122}
seed_im=${10:-3.42969220031597694E-004}
snapshot="$PWD/${SNAPDIR:-snapshots}/$model-$donor.bin"
if [[ $axis == .80 ]]; then snapshot="$PWD/snapshots/$model-rot-$donor.bin"; fi
cat > "inputs/$tag.nml" <<NML
&error_split
 model='$model', stage='$stage', variant='$variant',
 donor_size=$donor, receiver_size=$receiver, requested_axis=$axis,
 snapshot_file='$snapshot', tolerance=1.e-12, polish_tol=1.e-12,
 seed_re=$seed_re,0., seed_im=$seed_im,0., strict=.true.${PARTS:+, parts=$PARTS}${TRIALS:+, trial_orders=$TRIALS}
/
NML
bash locked-run.sh "$tag" "./$binary" "inputs/$tag.nml" > "logs/$tag.log" 2>&1
