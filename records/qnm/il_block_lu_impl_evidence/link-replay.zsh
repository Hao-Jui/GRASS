#!/bin/zsh
set -eux
root=$1
driver=$root/scratch/driver
build=$root/build
scratch=$driver/replay
mkdir -p "$scratch"
cd "$scratch"
src=$root/src/perturbation/perturbation_grid_mod.f90
{
  cat <<'F90'
module wrong_sweep_mod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use precision_mod, only: wp
  use perturbation_grid_mod, only: block_row
  use lapack_interfaces_mod, only: zgetrs, zgemm
  implicit none
contains
F90
  awk '
    /^  subroutine factor_block_banded\(/ {copy=1}
    copy && /integer :: nb, b, j, size_b, size_other, d,/ {$0=$0 ", k"}
    copy && /call zgetrf\(/ {
      print "      info = 0"
      print "      do k = 1, size_b"
      print "        rows(b)%pivots(k) = k"
      print "        if (rows(b)%diagonal(k,d+k-1) == 0._wp .or. &"
      print "            .not. ieee_is_finite(abs(rows(b)%diagonal(k,d+k-1)))) then"
      print "          info = k"
      print "          exit"
      print "        end if"
      print "        if (k == size_b) cycle"
      print "        rows(b)%diagonal(k+1:size_b,d+k-1) = &"
      print "          rows(b)%diagonal(k+1:size_b,d+k-1)/rows(b)%diagonal(k,d+k-1)"
      print "        call zgemm(\047N\047, \047N\047, size_b-k, size_b-k, 1, -one, &"
      print "          rows(b)%diagonal(k+1:size_b,d+k-1:d+k-1), size_b-k, rows(b)%diagonal(k:k,d+k:d+size_b-1), 1, &"
      print "          one, rows(b)%diagonal(k+1:size_b,d+k:d+size_b-1), size_b-k)"
      print "      end do"
      replaced=1
      next
    }
    copy {print}
    /^  end subroutine apply_block_inverse$/ {copy=0; finished=1}
    END {if (!replaced || !finished) exit 1}
  ' "$src"
  echo 'end module wrong_sweep_mod'
} > wrong_sweep.f90
gfortran -O3 -march=native -ffree-line-length-none -I"$build/ci_mod" -J"$scratch" wrong_sweep.f90 "$driver/replay.f90" \
  "$build/libgrass_ci.a" -framework Accelerate -L/opt/homebrew/opt/fftw/lib -Wl,-rpath,/opt/homebrew/opt/fftw/lib -lfftw3 -o replay
