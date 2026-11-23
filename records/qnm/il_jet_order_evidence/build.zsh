#!/bin/zsh
set -eu

repo=$1
stage=$2
part=$3
evidence=$repo/records/qnm/il_jet_order_evidence

case $part in
  production)
    mkdir -p "$stage"/{eos,Cont,Res,mod}
    cp "$repo/CMakeLists.txt" "$stage/CMakeLists.txt"
    cp "$repo/tests/CI/para_panel.f90" "$stage/para_panel.f90"
    rg -q 'sacra_export = \.false\.' "$stage/para_panel.f90"
    ln -sfn "$repo/src" "$stage/src"
    ln -sfn "$repo/tests" "$stage/tests"
    ln -sfn "$repo/eos/Polytrope" "$stage/eos/Polytrope"
    for eos in neutral_N1_K100 MPA1_SR; do
      cp "/Users/horay/ptmp/GRASS/eos/$eos.dat" "$stage/eos/$eos.dat"
      md5 "$stage/eos/$eos.dat"
    done
    cmake -S "$stage" -B "$stage/build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
      -DGRASS_PARAMETER_PANEL="$stage/para_panel.f90"
    cmake --build "$stage/build" --parallel 2 --target grass_lib
    ;;
  scratch)
    sed -n '/^  subroutine equilibrium(target)$/,/^  end subroutine fix_baryon_mass$/p' \
      "$repo/records/qnm/il_math_study_evidence/il_study.f90" > "$stage/mod/il_study_equilibrium.inc"
    rg -q '^  end subroutine fix_baryon_mass$' "$stage/mod/il_study_equilibrium.inc"
    gfortran -O3 -march=native -fcheck=bounds -ffree-line-length-none -Wl,-stack_size,0x4000000 \
      -I"$stage/build/mod" -I"$stage/mod" -J"$stage/mod" \
      "$evidence/il_jet_mod.f90" "$evidence/il_jet_order.f90" "$stage/bin/libgrass.a" \
      -L"$(pkg-config --variable=libdir fftw3)" -lfftw3 -framework Accelerate -o "$stage/il_jet_order"
    ;;
  *) exit 2 ;;
esac
