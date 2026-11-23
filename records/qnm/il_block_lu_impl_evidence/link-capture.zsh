#!/bin/zsh
set -eux
driver=$1
build=$2
scratch=$3
shift 3
objects=$build/CMakeFiles/grass_ci_lib.dir/src/perturbation
objcopy=/opt/homebrew/opt/llvm/bin/llvm-objcopy
mkdir -p "$scratch"
cd "$scratch"
rename_object() {
  "$objcopy" --redefine-sym="$2=$3" --dump-section="__TEXT,__text=$1.before" "$objects/$1.f90.o" "$1.o"
  "$objcopy" --dump-section="__TEXT,__text=$1.after" "$1.o" "$1.check.o"
  cmp "$1.before" "$1.after"
}
solve=___perturbation_grid_mod_MOD_solve_block_system
pairs=___f_mode_continuation_mod_MOD_real_generalized_eigenpairs
rename_object perturbation_grid_mod "$solve" _grass_solve_original_
rename_object f_mode_continuation_mod "$pairs" _grass_pairs_original_
flags=(-O3 -march=native -ffree-line-length-none -I"$build/ci_mod" -J"$scratch")
gfortran "${flags[@]}" -cpp "$@" -c "$driver/capture.f90"
"$objcopy" --redefine-sym="___capture_mod_MOD_observe_solve=$solve" \
  --redefine-sym="___capture_mod_MOD_observe_eigen=$pairs" capture.o interpose.o
gfortran "${flags[@]}" "$driver/capture_driver.f90" interpose.o perturbation_grid_mod.o f_mode_continuation_mod.o \
  "$build/libgrass_ci.a" -framework Accelerate -L/opt/homebrew/opt/fftw/lib -Wl,-rpath,/opt/homebrew/opt/fftw/lib -lfftw3 -o capture
