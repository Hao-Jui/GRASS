#!/bin/bash
# Raw-stream sentinels of the routes outside IL (trial-jet lane harness): base 2187a79 vs this tree, cmp per row.
set -euo pipefail
cd "$(dirname "$0")"
compiler=/opt/homebrew/bin/gfortran
flags=(-ffree-line-length-none -O3 -march=native)
for revision in base new; do
  if [[ $revision == base ]]; then tree=base-src; mods=base-build/ci_mod; archive=base-build/libgrass_ci.a
  else tree=/Users/horay/ptmp/GRASS.wt/il_surface; mods=build/ci_mod; archive=build/libgrass_ci.a; fi
  perl hook.pl "$tree/src/perturbation/perturbation_grid_mod.f90" > mod-$revision/perturbation_grid_mod.f90
  "$compiler" "${flags[@]}" -I "$mods" -J mod-$revision -c mod-$revision/perturbation_grid_mod.f90 \
    -o mod-$revision/perturbation_grid_mod.o
  "$compiler" "${flags[@]}" -I mod-$revision -I "$mods" sentinel-driver.f90 mod-$revision/perturbation_grid_mod.o \
    independent.o "$archive" -L/opt/homebrew/opt/fftw/lib -lfftw3 -framework Accelerate -lstdc++ -o "sentinel-$revision"
done
IFS=, read -r -a rows <<< "${ROWS:-basis n1 201,disp n1 201,disp il 201,radial n1 201,axis il 201,sigma sigma 401,tide tide 401}"
for row in "${rows[@]}"; do
  read -r stage model p <<< "$row"
  tag="$stage-$model-$p"
  cat > "inputs/sent-$tag.nml" <<NML
&error_split
 model='$model', stage='sent_$stage', variant='own',
 donor_size=$p, receiver_size=$p, snapshot_file='$PWD/snapshots/$model-$p.bin',
 tolerance=1.e-12, polish_tol=1.e-12, seed_re=0.72560166970,0., seed_im=-1.e-6,0.
/
NML
  for revision in base new; do
    bash locked-run.sh "sent-$tag-$revision" "./sentinel-$revision" "inputs/sent-$tag.nml" "evidence/$tag-$revision.bin" \
      > "logs/sentinel-$tag-$revision.log" 2>&1
  done
  cmp "evidence/$tag-base.bin" "evidence/$tag-new.bin" && \
    printf 'BITWISE %s %s bytes\n' "$tag" "$(wc -c < "evidence/$tag-new.bin" | tr -d ' ')"
done
