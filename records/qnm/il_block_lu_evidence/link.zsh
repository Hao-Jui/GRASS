#!/bin/zsh
set -eux
src=$PWD/records/qnm/il_block_lu_evidence
build=$PWD/build
scratch=$build/il_block_lu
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

{
  print -r -- 'module landed_kernels_mod
  use precision_mod, only: wp
  use perturbation_grid_mod, only: block_row
  use lapack_interfaces_mod, only: zgetrf, zgetrs, zgemm
  implicit none
contains'
  awk '/^  subroutine factor_block_tridiagonal\(/,/^  end subroutine apply_block_inverse$/ {
    print; if (/^  end subroutine apply_block_inverse$/) done=1
  } END {if (!done) exit 1}' "$src/../../../src/perturbation/perturbation_grid_mod.f90"
  print -r -- 'end module landed_kernels_mod'
} > landed_kernels.f90

flags=(-O3 -march=native -ffree-line-length-none -I"$build/ci_mod" -I"$scratch" -J"$scratch")
gfortran "${flags[@]}" -c landed_kernels.f90 "$src/node_blocks.f90" "$src/observe.f90"
"$objcopy" --redefine-sym="___observe_mod_MOD_observe_solve=$solve" \
  --redefine-sym="___observe_mod_MOD_observe_eigen=$pairs" observe.o interpose.o
gfortran "${flags[@]}" "$src/measure.f90" node_blocks.o landed_kernels.o interpose.o \
  perturbation_grid_mod.o f_mode_continuation_mod.o "$build/libgrass_ci.a" \
  -framework Accelerate -L/opt/homebrew/opt/fftw/lib -Wl,-rpath,/opt/homebrew/opt/fftw/lib -lfftw3 -o measure
