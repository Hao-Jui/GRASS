#!/bin/zsh
# usage: trials.sh "j k" ...  (scratch panel; rebuild + run per trial space)
for jk in "$@"; do
  j=${jk% *}; k=${jk#* }
  sed -i '' -E "s/neutral_j_max = [0-9]+, neutral_k_max = [0-9]+/neutral_j_max = $j, neutral_k_max = $k/" src/para_panel.f90
  cmake --build build --target grass -j 2 > /dev/null 2>&1 || { echo build fail; exit 1; }
  rm -f Cont/neutral_mode.dat
  ./build/grass > run/m2_j${j}k${k}.log 2>&1
  echo "== j=$j k=$k exit=$? evals=$(grep -c EVAL2D run/m2_j${j}k${k}.log)"
  grep -E "ERROR|neutral: (status|lambda|refreshed)" run/m2_j${j}k${k}.log | tail -3
  grep EVAL2D run/m2_j${j}k${k}.log | tail -1
done
