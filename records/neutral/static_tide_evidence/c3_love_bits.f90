! Disposable evidence: compare the extracted expression with base analysis_mod:306-310.
program c3_love_bits
  use, intrinsic :: iso_fortran_env, only: int64
  use precision_mod, only: wp
  use sphere_mod, only: k2_from_surface_y
  implicit none
  real(wp) :: cc, yy, dom, original, extracted
  integer :: i, j, count

  count = 0
  do i = 1, 32
    cc = 0.01_wp*real(i,wp)
    do j = 0, 8
      yy = -1._wp+0.5_wp*real(j,wp)
      dom = 2.0_wp * cc * (6.0_wp - 3.0_wp * yy + 3.0_wp * cc * (5.0_wp * yy - 8.0_wp)) &
          + 4.0_wp * cc**3 * (13.0_wp - 11.0_wp * yy + cc * (3.0_wp * yy - 2.0_wp) + 2.0_wp * cc**2 * (1.0_wp + yy)) &
          + 3.0_wp * (1.0_wp - 2.0_wp * cc)**2 * (2.0_wp * cc * (yy - 1.0_wp) - yy + 2.0_wp) * log(1.0_wp - 2.0_wp * cc)
      original = 8.0_wp / 5.0_wp * cc**5 * (1.0_wp - 2.0_wp * cc)**2 * (2.0_wp * cc * (yy - 1.0_wp) - yy + 2.0_wp) &
            / dom * 2.0_wp / cc**(2*2+1) / real(2*2-1, wp)
      extracted = k2_from_surface_y(cc, yy) * 2.0_wp / cc**(2*2+1) / real(2*2-1, wp)
      if (transfer(original,0_int64) /= transfer(extracted,0_int64)) then
        write(*,'(A,4ES24.15)') 'Love2 bit mismatch: ', cc, yy, original, extracted
        stop 1
      end if
      count = count+1
    end do
  end do
  write(*,'(A,I0)') 'Love2 bit-identical scalar cases: ',count
end program c3_love_bits
