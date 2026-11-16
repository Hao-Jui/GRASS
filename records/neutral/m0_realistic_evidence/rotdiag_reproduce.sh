#!/bin/bash
# DISPOSABLE replay recipe. Solver instrumentation is Fortran in rotdiag_private.patch.
# Execute outside the checkout; deletes nothing automatically. No production changes.
set -eu
repo=/Users/horay/ptmp/GRASS
scratch=${1:-/Users/horay/.celephais/scratch/grass-rotdiag-replay}
evidence=$repo/records/neutral/m0_realistic_evidence
if [ -e "$scratch" ]; then echo "Refusing existing scratch: $scratch" >&2; exit 1; fi
mkdir -p "$scratch"
git -C "$repo" archive 0639afc209a4d1fde8bf28c3ce2efe6c417b882e CMakeLists.txt src tests eos/Polytrope | tar -x -C "$scratch"
cd "$scratch"
cp tests/CI/para_panel.f90 src/para_panel.f90
for eos_table in "$repo"/eos/*.dat; do ln -s "$eos_table" eos/; done
patch -p1 < "$evidence/rotdiag_private.patch"
cp "$evidence/rotdiag_guard.sh" run_job.sh
chmod +x run_job.sh
mkdir logs
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# Estimate: build <0.4 GiB, diagnostic <0.5 GiB. Guard: 595 s, 2 GiB, zero new swapouts.
sysctl vm.swapusage
ls -t /Library/Logs/DiagnosticReports/JetsamEvent-*.ips 2>/dev/null | head -1 || true
./run_job.sh logs/configure cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
jobs=2
if ps -axo comm= | awk '/cmake|f951|cc1|\/make$/{found=1} END{exit !found}'; then jobs=1; fi
./run_job.sh logs/build cmake --build build --target test_m0_rotating rotating_diagnosis -j "$jobs"
for case_name in n1 mpa1; do
  mkdir -p "$case_name/Cont" "$case_name/Res"
  ln -s ../eos "$case_name/eos"
  if [ "$case_name" = n1 ]; then eos_name=neutral_N1_K100; radial_root=2.590575300e15;
  else eos_name=MPA1; radial_root=2.116339674e15; fi
  cat > "$case_name/reproduce.nml" <<NML
&m0_rotating
 SDIV=401, MDIV=41, equation_of_state='$eos_name', neutral_equilibrium_tol=1e-12,
 radial_root_energy=$radial_root, axis_deltas=1e-2, 5e-3, 2e-3, j_trial=5, k_trial=3, fd_eps=1e-6,
 linear_tol=1e-8, min_overlap=0.7, root_tol=1e-9, local_bar=1e-8, true_residual_bar=1e-6,
 euler_bar=0.05, extrapolant_bar=2e-4, variant_axis=0.8, variant_bar=1e-3,
 variant_energies=1.6e15, 2.6e15, run_variants=.false., run_refusals=.false.
/
NML
  for stage in 1 2 3 4; do
    echo "&diagnosis equation_of_state='$eos_name', rotdiag_stage=$stage, j_trial=5, k_trial=3 /" > "$case_name/stage$stage.nml"
  done
  echo "&diagnosis equation_of_state='$eos_name', rotdiag_stage=2, j_trial=7, k_trial=3 /" > "$case_name/extra.nml"
  (
    cd "$case_name"
    rc=0
    ../run_job.sh "../logs/${case_name}_reproduction" ../build/tests/test_m0_rotating reproduce.nml || rc=$?
    if [ "$case_name" = n1 ]; then test "$rc" = 0; else test "$rc" = 1; fi
    test -s root_state.bin
  )
done
# The observed order: D, B, A, C; each class runs N1 first.
for item in 1:d 2:b 3:a 4:c; do
  stage=${item%:*}; tag=${item#*:}
  for case_name in n1 mpa1; do
    (cd "$case_name"; ../run_job.sh "../logs/${case_name}_${tag}" ../build/tests/rotating_diagnosis "stage$stage.nml")
  done
done
# Extra (7,3) was taken after C left the Euler failure unassigned; replay that one contrast.
for case_name in n1 mpa1; do
  (cd "$case_name"; ../run_job.sh "../logs/${case_name}_e" ../build/tests/rotating_diagnosis extra.nml)
done
# Postprocessing only (estimated RSS <0.2 GiB):
./run_job.sh logs/postprocess python3 "$evidence/rotdiag_postprocess.py" "$scratch"
# Preserve only the six named evidence files and the record; remove this scratch tree after review.
