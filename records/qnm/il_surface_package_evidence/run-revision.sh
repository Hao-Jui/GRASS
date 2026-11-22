#!/bin/bash
# Revision bar measurements (frozen 1601 donor unless stated), each once under the suite lock.
cd "$(dirname "$0")"
bash run-variant.sh rev-driver rev ""
for p in 201 401 801; do bash run-case.sh rev-driver rev-rot-$p il root J 1601 $p -1. 1.41540526786568122 3.42969220031597694E-004; done
for row in 'f4 2.4863472506778 1.0401718585582e-7' 'p4 4.8580899212022 1.2290729140402e-8'; do
  read -r mode re im <<< "$row"
  for p in 201 401 801; do bash run-case.sh rev-driver wrev-$mode-$p ilsphere root J 1601 $p -1. $re $im || true; done
done
for p in 401 801; do SNAPDIR=snap4 bash run-case.sh rev-driver bg3201rev-ilsphere-$p ilsphere root J 3201 $p -1. 1.66144677 0.0008193416; done
bash run-case.sh rev-driver frev-ilmpa-201 ilmpa form J 1601 201 -1. 1.4847495913258923 0.00079467659116198028
for p in 201 401; do bash run-case.sh rev-driver rev-survey-$p il survey J 1601 $p; done
for v in bases d2s rev; do for p in 201 401; do bash run-case.sh $v-driver sph-$v-survey-$p ilsphere survey J 1601 $p; done; done
